//! Recover production for a proposed sequence of setup masks.
//! Move units to earlier open periods with room, cheapest first.
//! Only a complete plan satisfying every limit can replace a point.

use super::{ITEMS, Model, PERIODS};

fn open(masks: &[u16], j: usize, t: usize) -> bool {
    masks[t] & (1 << j) != 0
}

struct Plan {
    units: [u32; ITEMS * PERIODS],
    load: [u32; PERIODS],
}

impl Plan {
    fn new(model: &Model, masks: &[u16]) -> Option<Self> {
        let mut plan = Self {
            units: [0; ITEMS * PERIODS],
            load: [0; PERIODS],
        };
        let n = model.capacity.len();

        for (j, path) in model.lots.chunks_exact(n).enumerate() {
            let mut required = 0;
            for (t, lot) in path.iter().enumerate().rev() {
                required += lot.stage.data[0];

                if open(masks, j, t) {
                    plan.units[j * n + t] = required;
                    plan.load[t] += required + lot.time;
                    required = 0;
                }
            }

            if required != 0 {
                return None;
            }
        }

        Some(plan)
    }

    fn move_earlier(&mut self, model: &Model, masks: &[u16], t: usize) -> Option<()> {
        let n = model.capacity.len();
        let m = model.lots.len() / n;
        let mut best = None;

        for j in 0..m {
            let available = self.units[j * n + t];
            if available == 0 {
                continue;
            }

            let mut held = 0;
            for at in (0..t).rev() {
                let [_, limit, _, unit, hold, _] = model.at(j, at).stage.data;
                held += hold;
                if !open(masks, j, at) {
                    continue;
                }
                let room = model.capacity[at].saturating_sub(self.load[at]);
                let free = limit.saturating_sub(self.units[j * n + at]);
                let quantity = room.min(free).min(available);
                if quantity != 0 {
                    let cost = unit + held - model.at(j, t).stage.data[3];
                    if best.is_none_or(|(price, _, _, _)| cost < price) {
                        best = Some((cost, j, at, quantity));
                    }
                    // Costs are nondecreasing as we move earlier.
                    break;
                }
            }
        }

        let (_, j, at, quantity) = best?;
        let amount = quantity.min(self.load[t] - model.capacity[t]);
        self.units[j * n + t] -= amount;
        self.units[j * n + at] += amount;
        self.load[t] -= amount;
        self.load[at] += amount;
        Some(())
    }

    fn cost(&self, model: &Model) -> Option<i64> {
        let mut stock = 0u32;
        let mut value = 0;
        for (lot, &amount) in model.lots.iter().zip(&self.units) {
            let [d, limit, fee, unit, hold, max_stock] = lot.stage.data;
            stock = (stock + amount).checked_sub(d)?;
            if amount > limit || stock > max_stock {
                return None;
            }
            if amount > 0 {
                value += i64::from(fee);
            }
            value += i64::from(unit) * i64::from(amount) + i64::from(hold) * i64::from(stock);
        }
        (stock == 0).then_some(value)
    }

    fn write(&self, model: &Model, x: &mut [f64]) {
        let mut stock = 0;
        for (lot, &amount) in model.lots.iter().zip(&self.units) {
            stock = stock + amount - lot.stage.data[0];
            lot.stage.assign(x, amount, stock);
        }
    }
}

pub(super) fn improve(
    model: &Model,
    masks: &[u16],
    upper: i64,
    x: &mut [f64],
    stop: &dyn Fn() -> bool,
) -> Option<i64> {
    let mut plan = Plan::new(model, masks)?;
    for (t, &capacity) in model.capacity.iter().enumerate() {
        while plan.load[t] > capacity {
            if stop() {
                return None;
            }
            plan.move_earlier(model, masks, t)?;
        }
    }
    let value = plan.cost(model)?;
    if value >= upper {
        return None;
    }
    plan.write(model, x);
    Some(value)
}
