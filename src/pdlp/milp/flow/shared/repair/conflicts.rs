//! Resolve collisions between independent minimum-cost orders.
//!
//! If the plans fit, their total cost also proves optimality in this
//! branch. Otherwise some period has excess E. If m orders there can
//! still shrink, at least one must release ceil(E/m) units of line
//! time. Branch on which one does so first, including its setup time
//! when an order disappears.
//!
//! A branch restricts just one product. Recompute that path and keep
//! all other costs as lower bounds. The complementary restriction
//! preserves the current minimum since the unchanged order satisfies
//! it. Its minimum load also reduces the room for subsequent orders.
//! A tighter restriction may make an old path infeasible on the line,
//! but never reduces its minimum cost.

use super::{INF, Model, PERIODS, PRODUCTS, Plan, SCALE, Scratch, Window, usage};

const WORK: usize = 1 << 21;
const DEPTH: usize = 64;

#[derive(Clone, Copy, Default)]
struct Range {
    lo: u16,
    hi: u16,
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
    best: i64,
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
            let window = Window {
                lo: usize::from(lo),
                hi: usize::from(hi).min(room as usize),
                fee: i64::from(fee) * SCALE,
                unit: i64::from(unit) * SCALE,
            };
            (window, None)
        });

        Some(best.unwrap_or(INF))
    }

    fn solve(&mut self) -> Option<()> {
        let mut total = 0;

        for &j in self.order {
            self.cost[j] = self.minimum(j)?;
            total += self.cost[j];

            if total >= self.best {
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
        if excess == 0 {
            self.plan.write(self.model, self.x);
            self.best = total;
            return Some(());
        }

        if depth == DEPTH {
            return None;
        }

        self.split(at, excess.div_ceil(count), total, depth)
    }

    fn split(&mut self, t: usize, step: u32, total: i64, depth: usize) -> Option<()> {
        let n = self.model.capacity.len();
        let saved = self.reserved[t];
        let mut minimum = [0; PRODUCTS];

        for &j in self.order {
            minimum[j] = self.bounds[j * n + t].lo;
        }

        for &j in self.order {
            if total >= self.best || self.reserved[t] > self.model.capacity[t] {
                break;
            }
            let i = j * n + t;
            let lot = &self.model.lots[i];
            let load = usage(lot, self.plan.amounts[i]);
            let old = self.bounds[i];

            if load < step {
                continue;
            }
            let hi = (load - step).saturating_sub(lot.time) as u16;

            if hi < old.lo {
                continue;
            }

            self.bounds[i].hi = hi;
            let previous = self.cost[j];
            let cost = self.minimum(j)?;
            debug_assert!(cost >= previous);
            let bound = total - previous + cost;

            if bound < self.best {
                let mut orders = [0; PERIODS];
                orders[..n].copy_from_slice(&self.plan.amounts[j * n..][..n]);
                self.cost[j] = cost;
                self.plan.replace(self.model, j, &self.work.orders);
                self.visit(bound, depth + 1)?;
                self.plan.replace(self.model, j, &orders);
                self.cost[j] = previous;
            }

            // The order originally consumed strictly more than the
            // branch allows, so hi+1 still fits in its original range.
            let lo = hi + 1;
            self.bounds[i] = Range { lo, hi: old.hi };
            self.reserved[t] += usage(lot, lo) - usage(lot, old.lo);
        }
        self.reserved[t] = saved;

        for &j in self.order {
            self.bounds[j * n + t].lo = minimum[j];
        }
        Some(())
    }
}

pub(super) fn improve(
    work: &mut Scratch,
    plan: &mut Plan,
    model: &Model,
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
    let mut search = Search {
        model,
        plan,
        work,
        bounds: &mut bounds[..model.lots.len()],
        order,
        reserved: [0; PERIODS],
        cost: [0; PRODUCTS],
        cells,
        left: WORK,
        best: ceiling,
        x,
        stop,
    };

    if search.solve().is_some() && search.best < INF {
        debug_assert!(search.best >= *lower * SCALE);
        *lower = search.best / SCALE;
    }

    search.best < ceiling
}

#[cfg(test)]
mod tests;
