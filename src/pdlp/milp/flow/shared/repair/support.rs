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

    fn adjust(&self, model: &Model, j: usize, other: &Self, difference: i64, tolls: &mut [i64]) {
        let mut violation = difference;
        let mut norm = 0i64;
        let mut delta = [0i64; PERIODS];
        for (t, &price) in tolls.iter().enumerate() {
            let i = j * tolls.len() + t;
            let use_at = |plan: &Self| i64::from(usage(&model.lots[i], plan.amounts[i]));
            let change = use_at(other) - use_at(self);
            violation -= change * price;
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
    if best >= cost || cells.clone().any(|width| width > work.before.len()) || stop() {
        return best;
    }
    let rounds = ((1 << 18) / cells.sum::<usize>()).min(48);
    let mut other = Plan {
        load: [0; PERIODS],
        amounts: vec![0; model.lots.len()],
    };
    let mut strongest = [0; PERIODS];
    let mut peak = i64::MIN;
    let mut balancing = !feasible;
    let mut norms = [0.; PERIODS];
    let mut step = super::rate(model) as f64 / 2.;
    for k in 0..rounds {
        if stop() {
            break;
        }
        let mut value = 0;
        for j in 0..m {
            if work
                .replace(model, j, &mut other, tolls, Some(0), None)
                .is_none()
            {
                return best;
            }
            value += work.before[0];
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
                let slope = f64::from(other.load[t]) - f64::from(model.capacity[t]);
                if slope == 0. || (*v == 0 && slope < 0.) {
                    continue;
                }
                norms[t] += slope * slope;
                let new =
                    (*v + (step * slope / norms[t].sqrt()).round() as i64).clamp(0, 65535 * SCALE);
                changed |= *v != new;
                *v = new;
            }
            if !changed {
                break;
            }
            step *= 0.93;
            continue;
        }
        if k == 0 {
            for (t, price) in tolls.iter_mut().enumerate() {
                if plan.load[t] < model.capacity[t] {
                    *price = 0;
                }
            }
        }
        let mut prior = [0i64; PERIODS];
        prior[..n].copy_from_slice(tolls);
        for (j, &charge) in charges[..m].iter().enumerate() {
            plan.adjust(model, j, &other, charge - other.cost(model, j), tolls);
        }
        if k >= 11 || (k > 0 && prior[..n] == *tolls) {
            balancing = true;
            tolls.copy_from_slice(&strongest[..n]);
        }
    }
    if peak != i64::MIN {
        tolls.copy_from_slice(&strongest[..n]);
    }
    best
}
