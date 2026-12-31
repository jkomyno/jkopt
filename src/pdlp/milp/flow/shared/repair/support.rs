//! Look for capacity prices supporting a feasible schedule. An unused
//! slot needs no rent. For each competing product plan, the proposed
//! plan must cost no more at the desired prices. This is a half-space
//! in at most one variable per period. Project onto violated half-spaces,
//! repricing all products together before accepting a new lower bound.

use super::{Model, PERIODS, PRODUCTS, Plan, SCALE, Scratch, usage};

impl Plan {
    pub(super) fn cost(&self, model: &Model, j: usize) -> i64 {
        let n = model.capacity.len();
        let mut start = 0;
        let mut value = 0;

        for i in j * n..j * n + n {
            let [d, _, setup, unit, hold, _] = model.lots[i].stage.data;
            let made = u32::from(self.amounts[i]);
            start = start + made - d;
            value += i64::from(unit) * i64::from(made) + i64::from(hold) * i64::from(start);

            if made != 0 {
                value += i64::from(setup);
            }
        }
        value * SCALE
    }

    fn adjust(
        &self,
        model: &Model,
        j: usize,
        other: &[u16],
        difference: i64,
        old: &[i64],
        tolls: &mut [i64],
    ) {
        let mut violation = difference;
        let mut norm = 0i64;
        let mut delta = [0i64; PERIODS];

        for (t, &price) in tolls.iter().enumerate() {
            let i = j * tolls.len() + t;
            let load = i64::from(usage(&model.lots[i], other[t]));
            let change = load - i64::from(usage(&model.lots[i], self.amounts[i]));
            violation += load * old[t] - change * price;

            if self.load[t] == model.capacity[t] && (change > 0 || price > 0) {
                delta[t] = change;
                norm += change * change;
            }
        }
        if violation <= 0 || norm == 0 {
            return;
        }
        // Floating point proposes tolls only. The dynamic programs
        // below verify their value with integral arithmetic.
        let step = violation as f64 / norm as f64;

        for (price, change) in tolls.iter_mut().zip(delta) {
            *price = (*price + (step * change as f64).round() as i64).clamp(0, 65535 * SCALE);
        }
    }
}

pub(super) fn lower(
    model: &Model,
    plan: &Plan,
    tolls: &mut [i64],
    order: &[usize],
    work: &mut Scratch,
    mut best: i64,
    stop: &impl Fn() -> bool,
) -> i64 {
    let n = model.capacity.len();
    let m = model.lots.len() / n;
    let mut charges = [0; PRODUCTS];

    for (j, charge) in charges[..m].iter_mut().enumerate() {
        *charge = plan.cost(model, j);
    }

    let feasible = plan.feasible(model);
    let cost = if feasible {
        charges.iter().sum::<i64>() / SCALE
    } else {
        i64::MAX
    };

    let cells = model.lots.iter().map(|lot| lot.stage.data[5] as usize + 1);

    // A clipped row is fine for a proposal, never for a proof.
    if best >= cost || cells.clone().any(|width| width > work.width()) || stop() {
        return best;
    }
    let rounds = ((1 << 18) / cells.sum::<usize>()).min(48);
    let mut strongest = [0; PERIODS];
    let mut peak = i64::MIN;
    let mut balancing = !feasible;
    let mut norms = [0.; PERIODS];
    // On wide layers the plan depends more on the common prices.
    // Carry a step forward while pressure keeps the same sign.
    // Reversing direction drops that momentum. Only a fresh integral
    // pricing pass can raise the bound.
    let mut previous = [0_f64; PERIODS];
    let (mut step, cooling) = if work.compact {
        (super::rate(model) as f64 / 2., 0.93)
    } else {
        (2. * super::rate(model) as f64, 0.98)
    };

    for k in 0..rounds {
        if stop() {
            break;
        }

        // Evaluate this pass at common fixed prices. Updates only
        // affect the next pass, so a single product buffer suffices.
        let mut proposal = [0; PERIODS];
        let next = &mut proposal[..n];
        next.copy_from_slice(tolls);

        if k == 0 && !balancing {
            for (t, price) in next.iter_mut().enumerate() {
                if plan.load[t] < model.capacity[t] {
                    *price = 0;
                }
            }
        }

        let mut load = [0u32; PERIODS];
        let mut value = 0;

        // Successive price adjustments share one proposal. Use the same
        // order as the primal moves, independent of input numbering.
        for &j in order {
            let charge = charges[j];
            let Some(price) = work.price(model, j, plan, tolls, Some(0), None) else {
                return best;
            };
            value += price;

            if balancing {
                for (t, used) in load[..n].iter_mut().enumerate() {
                    *used += usage(&model.lots[j * n + t], work.orders[t]);
                }
            } else {
                plan.adjust(model, j, &work.orders, charge - price, tolls, next);
            }
        }

        for (&price, &cap) in tolls.iter().zip(&model.capacity) {
            value -= price * i64::from(cap);
        }
        if value > peak {
            strongest[..n].copy_from_slice(tolls);
            peak = value;
        }
        best = best.max((value + SCALE - 1) / SCALE);

        if best >= cost {
            break;
        }

        // When the schedule is missing or cannot be supported, the
        // alternative products still give the slope for every toll.
        // Normalize each period by the load fluctuations seen there.
        if balancing {
            let mut changed = false;

            for (t, v) in tolls.iter_mut().enumerate() {
                let slope = f64::from(load[t]) - f64::from(model.capacity[t]);

                if slope == 0. || (*v == 0 && slope < 0.) {
                    continue;
                }
                norms[t] += slope * slope;
                let mut change = step * slope / norms[t].sqrt();

                if !work.compact && change * previous[t] > 0. {
                    change += previous[t];
                }
                previous[t] = change;
                let new = (*v + change.round() as i64).clamp(0, 65535 * SCALE);
                changed |= *v != new;
                *v = new;
            }

            if !changed {
                break;
            }

            step *= cooling;
            continue;
        }

        if k >= 11 || (k > 0 && next == tolls) {
            balancing = true;
            tolls.copy_from_slice(&strongest[..n]);
        } else {
            tolls.copy_from_slice(next);
        }
    }

    if peak != i64::MIN {
        tolls.copy_from_slice(&strongest[..n]);
    }

    best
}
