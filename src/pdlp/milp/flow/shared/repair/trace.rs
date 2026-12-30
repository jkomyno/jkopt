//! Recover a joint schedule from the independently priced paths.
//!
//! Read the paths backwards. Each transition spends its excess over
//! the best prefix to the same closing stock. At a period boundary we
//! must also pay for unused priced capacity. These nonnegative charges
//! telescope to actual cost minus the common lower bound. Only search
//! the discrepancy allowed by the next possible integer objective.

use super::{INF, Model, PRODUCTS, Plan, SCALE, Scratch};

const LOTS: usize = 256;
const CELLS: usize = 1 << 15;
const WORK: usize = 1 << 18;

struct Trace<'a> {
    model: &'a Model,
    tolls: &'a [i64],
    order: &'a [usize],
    prefix: Vec<i64>,
    offset: [usize; LOTS],
    end: [u16; PRODUCTS],
    x: &'a mut [f64],
    fuel: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Trace<'_> {
    // At most one frame per lot. None means interrupted, never excluded.
    fn visit(&mut self, t: usize, pos: usize, free: u32, allowance: i64) -> Option<bool> {
        let j = self.order[pos];
        let index = j * self.tolls.len() + t;
        let lot = &self.model.lots[index];
        let [d, limit, setup, unit, hold, _] = lot.stage.data;
        let end = self.end[j];
        let required = d + u32::from(end);
        let last = required.min(limit).min(free.saturating_sub(lot.time));
        let stocked = if t == 0 {
            0
        } else {
            self.model.lots[index - 1].stage.data[5]
        };
        let first = required.saturating_sub(stocked);
        if first > last {
            return Some(false);
        }
        let before = self.fuel;
        self.fuel = before.checked_sub((last - first + 1) as usize)?;
        if self.fuel / 2048 != before / 2048 && (self.stop)() {
            return None;
        }

        let priced = self.prefix[self.offset[index] + usize::from(end)];
        for q in first..=last {
            let start = required - q;
            let load = if q > 0 { q + lot.time } else { 0 };
            let mut cost = if t == 0 {
                0
            } else {
                self.prefix[self.offset[index - 1] + start as usize]
            };
            if cost >= INF {
                continue;
            }
            cost += SCALE
                * (i64::from(hold) * i64::from(end)
                    + i64::from(q) * i64::from(unit)
                    + if q > 0 { i64::from(setup) } else { 0 });
            cost += self.tolls[t] * i64::from(load);
            debug_assert!(cost >= priced);
            let remaining = allowance - (cost - priced);
            if remaining < 0 {
                continue;
            }

            self.end[j] = start as u16;
            let found = if pos + 1 == self.order.len() {
                let next = remaining - self.tolls[t] * i64::from(free - load);
                next >= 0 && (t == 0 || self.visit(t - 1, 0, self.model.capacity[t - 1], next)?)
            } else {
                self.visit(t, pos + 1, free - load, remaining)?
            };
            self.end[j] = end;
            if found {
                lot.stage.assign(self.x, q, u32::from(end));
                return Some(true);
            }
        }
        Some(false)
    }
}

pub(super) fn improve(
    (work, plan): (&mut Scratch, &mut Plan),
    model: &Model,
    tolls: &[i64],
    order: &[usize],
    lower: &mut i64,
    x: &mut [f64],
    stop: &impl Fn() -> bool,
) -> bool {
    let n = tolls.len();
    let m = order.len();
    let mut offset = [0; LOTS];
    let mut cells = 0;
    if model.lots.len() > LOTS || stop() {
        return false;
    }
    for (i, lot) in model.lots.iter().enumerate() {
        let width = 1 + lot.stage.data[5] as usize;
        if width > work.before.len() {
            return false;
        }
        offset[i] = cells;
        cells += width;
        if cells > CELLS {
            return false;
        }
    }
    let ceiling = if plan.feasible(model) {
        (0..m).map(|j| plan.cost(model, j)).sum::<i64>() / SCALE
    } else {
        i64::MAX
    };
    if *lower >= ceiling {
        return false;
    }

    let mut prefix = Vec::with_capacity(cells);
    let mut price = 0;
    for j in 0..m {
        if work
            .replace(model, j, plan, tolls, Some(0), Some(&mut prefix))
            .is_none()
        {
            return false;
        }
        price += work.before[0];
    }
    for (t, &limit) in model.capacity.iter().enumerate() {
        price -= tolls[t] * i64::from(limit);
    }
    *lower = (*lower).max((price + SCALE - 1) / SCALE);

    let mut trace = Trace {
        model,
        tolls,
        order,
        prefix,
        offset,
        end: [0; PRODUCTS],
        x,
        fuel: WORK,
        stop,
    };
    for _ in 0..64 {
        if *lower >= ceiling || stop() {
            return false;
        }
        match trace.visit(n - 1, 0, model.capacity[n - 1], *lower * SCALE - price) {
            Some(true) => return true,
            Some(false) => *lower += 1,
            None => return false,
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::milp::flow::{
        Stage,
        shared::{Lot, PERIODS, stock},
    };
    use std::cell::Cell;

    #[test]
    fn backwards_enumeration_and_early_stops_respect_the_joint_optimum() {
        let mut verified = 0;
        for seed in 0..192u32 {
            let mut model = Model {
                capacity: vec![4, 5, 3],
                lots: vec![],
            };
            let mut direct = Plan {
                load: [0; PERIODS],
                amounts: vec![0; 9],
            };
            for i in 0..9u16 {
                let t = usize::from(i % 3);
                let code = seed.rotate_right(u32::from(i)) % 37;
                let d = if t == 2 { 1 + u32::from(i) % 2 } else { 0 };
                let time = code % 2;
                model.lots.push(Lot {
                    stage: Stage {
                        produce: i,
                        switch: 9 + i,
                        stock: Some(18 + i),
                        data: [
                            d,
                            3,
                            code % 5,
                            (code / 3) % 3,
                            code % 3,
                            if t == 2 { 0 } else { 2 },
                        ],
                    },
                    time,
                });
                direct.amounts[usize::from(i)] = d as u16;
                if d > 0 {
                    direct.load[t] += d + time;
                }
            }
            assert!(!direct.feasible(&model));
            let exact = stock::solve(&model, &mut [0.; 27], &|| false).unwrap() as i64;
            for until in [0, 1, 2, 4, 8, usize::MAX] {
                let mut x = [-1.; 27];
                let mut trial = Plan {
                    load: direct.load,
                    amounts: direct.amounts.clone(),
                };
                let mut bound = 0;
                let checks = Cell::new(0);
                let found = improve(
                    (&mut Scratch::new(&model), &mut trial),
                    &model,
                    &[i64::from(seed % 3) * SCALE, 0, i64::from(seed % 7) * 2375],
                    &[2, 0, 1],
                    &mut bound,
                    &mut x,
                    &|| {
                        let calls = checks.get();
                        checks.set(calls + 1);
                        calls >= until
                    },
                );
                assert!(bound <= exact);
                if found {
                    assert_eq!(bound, exact);
                    let mut cost = 0.;
                    let mut load = [0; 3];
                    let mut start = 0.;
                    for (i, step) in model.lots.iter().enumerate() {
                        let [d, limit, setup, unit, hold, max] = step.stage.data;
                        let (q, on, end) = (x[i], x[i + 9], x[i + 18]);
                        assert_eq!(start + q - end, f64::from(d));
                        assert!((0.0..=f64::from(max)).contains(&end));
                        assert!((0.0..=f64::from(limit) * on).contains(&q));
                        assert_eq!(on, f64::from(q > 0.));
                        load[i % 3] += q as u32 + on as u32 * step.time;
                        cost += q * f64::from(unit) + on * f64::from(setup) + end * f64::from(hold);
                        start = end;
                    }
                    assert!(load.iter().zip(&model.capacity).all(|(a, b)| a <= b));
                    assert_eq!(cost, exact as f64);
                } else {
                    assert_eq!(x, [-1.; 27]);
                }
                if until == usize::MAX && found {
                    verified += 1;
                }
            }
        }
        assert_eq!(verified, 192);
    }
}
