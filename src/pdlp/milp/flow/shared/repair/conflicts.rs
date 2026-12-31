//! Resolve collisions between independent minimum-cost orders.
//!
//! Charge for load on one date and subtract the charge for all its
//! capacity. This is a lower bound. If a date has excess E and m orders
//! can shrink, some order must release at least ceil(E/m) units of time.
//! Conversely, if all orders fit, unused time on the priced date is
//! the entire gap between the bound and the cost of this plan. A cheaper
//! plan must fill enough of that time to cover the improvement.
//!
//! In either direction, branch on which order makes the required
//! change first. Recompute just that path. The complementary restriction
//! still admits its old minimum. Raising a minimum quantity also reserves
//! line time, so costs for the other paths remain valid lower bounds.

use super::{
    INF, JOINT_WORK, Lot, Model, PERIODS, PRODUCTS, Plan, SCALE, Scratch, Window, trace, usage,
};

use trace::Pass;

const DEPTH: usize = 64;

#[derive(Clone, Copy, Default)]
struct Range {
    lo: u16,
    hi: u16,
}

impl Range {
    // Cutting between zero and one includes the setup time in the
    // change. Subtract the setup only after computing the load cutoff.
    fn split(self, lot: &Lot, q: u16, step: u32, increase: bool) -> Option<(Self, Self)> {
        let load = usage(lot, q);
        let last = if increase {
            load + step - 1
        } else {
            load.checked_sub(step)?
        };

        let hi = u16::try_from(last.saturating_sub(lot.time)).ok()?;

        if !(self.lo..self.hi).contains(&hi) {
            return None;
        }
        let low = Self { hi, ..self };
        let high = Self { lo: hi + 1, ..self };
        Some(if increase { (high, low) } else { (low, high) })
    }
}

// Use one price so that an improvement with no overload forces a
// change on a known date. Prefer a large potential excess at a high
// price. Discount the price when the individual limits barely exceed
// line capacity. Any nonnegative price gives a valid lower bound.
fn bottleneck(model: &Model, tolls: &[i64]) -> (usize, i64) {
    let n = model.capacity.len();
    let mut load = [0; PERIODS];

    for path in model.lots.chunks_exact(n) {
        for (total, lot) in load.iter_mut().zip(path) {
            *total += usage(lot, lot.stage.data[1] as u16);
        }
    }

    let mut best = 0;
    let mut choice = (0, 0);

    for (t, &price) in tolls.iter().enumerate() {
        let score = price * i64::from(load[t].saturating_sub(model.capacity[t]));

        if score > best {
            best = score;
            let capacity = i64::from(model.capacity[t].max(1));
            choice = (t, price.min(score / capacity));
        }
    }
    choice
}

struct Search<'a> {
    model: &'a Model,
    order: &'a [usize],
    plan: &'a mut Plan,
    work: &'a mut Scratch,
    bounds: &'a mut [Range],
    reserved: [u32; PERIODS],
    cost: [i64; PRODUCTS],
    cells: [usize; PRODUCTS],
    left: usize,
    date: usize,
    toll: i64,
    best: i64,
    goal: i64,
    x: &'a mut [f64],
    stop: &'a dyn Fn() -> bool,
}

impl Search<'_> {
    // All costs here use the same integer scale as the path solver.
    // INF means the box is empty. None means interrupted.
    fn minimum(&mut self, j: usize) -> Option<i64> {
        self.left = self.left.checked_sub(self.cells[j])?;

        if (self.stop)() {
            return None;
        }
        let n = self.model.capacity.len();
        let path = &self.model.lots[j * n..][..n];
        let bounds = &self.bounds[j * n..][..n];
        let best = self.work.minimize(path, None, |t, lot| {
            let [_, _, fee, unit, _, _] = lot.stage.data;
            let Range { lo, hi } = bounds[t];
            let others = self.reserved[t] - usage(lot, lo);
            let room = self.model.capacity[t].saturating_sub(others + lot.time);
            let price = if t == self.date { self.toll } else { 0 };
            let window = Window {
                lo: usize::from(lo),
                hi: usize::from(hi).min(room as usize),
                fee: i64::from(fee) * SCALE + price * i64::from(lot.time),
                unit: i64::from(unit) * SCALE + price,
            };
            (window, None)
        });

        Some(best.unwrap_or(INF))
    }

    fn solve(&mut self) -> Option<()> {
        let mut total = -self.toll * i64::from(self.model.capacity[self.date]);

        for &j in self.order {
            self.cost[j] = self.minimum(j)?;

            if self.cost[j] == INF {
                return Some(());
            }
            total += self.cost[j];

            if total > self.best - SCALE {
                return Some(());
            }
            self.plan.replace(self.model, j, &self.work.orders);
        }
        self.visit(total, 0)
    }

    fn visit(&mut self, total: i64, depth: usize) -> Option<()> {
        let n = self.model.capacity.len();
        let (mut at, mut excess, mut count) = (0, 0, 1);

        // Prefer a line that forces a large change per movable order.
        for (t, &capacity) in self.model.capacity.iter().enumerate() {
            let over = self.plan.load[t].saturating_sub(capacity);

            if over == 0 {
                continue;
            }

            let movable = self
                .order
                .iter()
                .filter(|&&j| {
                    let i = j * n + t;
                    self.plan.amounts[i] > self.bounds[i].lo
                })
                .count() as u32;

            if movable == 0 {
                return Some(());
            }

            if over * count > excess * movable {
                (at, excess, count) = (t, over, movable);
            }
        }
        if excess != 0 {
            return self.split(at, excess.div_ceil(count), false, total, depth);
        }

        let idle = self.model.capacity[self.date] - self.plan.load[self.date];
        let value = total + self.toll * i64::from(idle);
        debug_assert_eq!(
            value,
            self.order
                .iter()
                .map(|&j| self.plan.cost(self.model, j))
                .sum::<i64>()
        );
        if value < self.best {
            self.plan.write(self.model, self.x);
            self.best = value;
        }

        // Every strict improvement saves at least one full cost unit.
        // A zero toll already closes the gap here.
        let allowance = self.best - SCALE - total;

        if allowance < 0 || self.best <= self.goal {
            return Some(());
        }
        let need = idle - (allowance / self.toll) as u32;
        let movable = self
            .order
            .iter()
            .filter(|&&j| {
                let i = j * n + self.date;
                self.plan.amounts[i] < self.bounds[i].hi
            })
            .count() as u32;

        if movable == 0 {
            return Some(());
        }

        self.split(self.date, need.div_ceil(movable), true, total, depth)
    }

    fn split(
        &mut self,
        t: usize,
        step: u32,
        increase: bool,
        total: i64,
        depth: usize,
    ) -> Option<()> {
        if depth == DEPTH {
            return None;
        }

        let n = self.model.capacity.len();
        let saved = self.reserved[t];
        let mut original = [Range::default(); PRODUCTS];

        for &j in self.order {
            original[j] = self.bounds[j * n + t];
        }

        for &j in self.order {
            if total > self.best - SCALE
                || self.best <= self.goal
                || self.reserved[t] > self.model.capacity[t]
            {
                break;
            }
            let i = j * n + t;
            let lot = &self.model.lots[i];
            let old = self.bounds[i];
            let Some((branch, rest)) = old.split(lot, self.plan.amounts[i], step, increase) else {
                continue;
            };

            let others = self.reserved[t] - usage(lot, old.lo);
            self.bounds[i] = branch;
            self.reserved[t] = others + usage(lot, branch.lo);
            let previous = self.cost[j];
            let cost = self.minimum(j)?;
            debug_assert!(cost >= previous);
            let bound = total - previous + cost;

            if cost != INF && bound <= self.best - SCALE {
                let mut orders = [0; PERIODS];
                orders[..n].copy_from_slice(&self.plan.amounts[j * n..][..n]);
                self.cost[j] = cost;
                self.plan.replace(self.model, j, &self.work.orders);
                self.visit(bound, depth + 1)?;
                self.plan.replace(self.model, j, &orders);
                self.cost[j] = previous;
            }

            self.bounds[i] = rest;
            self.reserved[t] = others + usage(lot, rest.lo);
        }
        self.reserved[t] = saved;

        for &j in self.order {
            self.bounds[j * n + t] = original[j];
        }
        Some(())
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
    let ceiling = if plan.feasible(model) {
        order.iter().map(|&j| plan.cost(model, j)).sum()
    } else {
        INF
    };

    if *lower * SCALE >= ceiling || stop() {
        return false;
    }

    // Every stock level must be represented. Clipped paths can
    // suggest a feasible order, but cannot bound an entire branch.
    let mut cells = [0; PRODUCTS];
    let mut bounds = [Range::default(); PERIODS * PRODUCTS];
    let n = model.capacity.len();

    for (i, lot) in model.lots.iter().enumerate() {
        let width = lot.stage.data[5] as usize + 1;

        if width > work.width() {
            return false;
        }
        cells[i / n] += width;
        bounds[i].hi = lot.stage.data[1] as u16;
    }

    // With many priced dates, one conflict at a time may lose
    // most of the price bound. Try to realize it directly if the
    // horizon is widely priced or we still need a feasible plan.
    let joint = work.compact;
    let priced = tolls.iter().filter(|&&price| price > 0).count();
    let probe = ceiling == INF || (!joint && priced * 4 >= n);
    let mut left = JOINT_WORK;

    if probe {
        if trace::improve(
            (work, plan),
            model,
            tolls,
            order,
            lower,
            (Pass::Recover, ceiling, x),
            stop,
        ) {
            return true;
        }
        if *lower * SCALE >= ceiling || stop() {
            return false;
        }

        left -= Pass::Recover.budget(joint);
    }
    if joint {
        left -= trace::WORK;
    } else if !probe {
        left -= trace::PROBE;
    }

    let (date, toll) = bottleneck(model, tolls);
    let mut search = Search {
        date,
        toll,
        goal: *lower * SCALE,
        model,
        plan,
        work,
        bounds: &mut bounds[..model.lots.len()],
        order,
        reserved: [0; PERIODS],
        cost: [0; PRODUCTS],
        cells,
        left,
        best: ceiling,
        x,
        stop,
    };

    if search.solve().is_some() {
        if search.best < INF {
            debug_assert!(search.best >= *lower * SCALE);
            *lower = search.best / SCALE;
        }
    } else if joint
        && trace::improve(
            (search.work, search.plan),
            model,
            tolls,
            order,
            lower,
            (Pass::Finish, search.best, search.x),
            stop,
        )
    {
        return true;
    }

    search.best < ceiling
}

#[cfg(test)]
mod tests;
