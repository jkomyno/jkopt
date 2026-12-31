//! Schedule one product against everything already booked on the line.
//! Initially charge for overruns, then enforce the residual capacities.
//! Each move can relocate any number of orders along one product path.
//! Only a complete plan satisfying every line limit can become a point.

use super::{Lot, Model, PERIODS, PRODUCTS, price::SCALE};

mod conflicts;
mod support;
mod trace;

const INF: i64 = 1 << 60;
const CELLS: usize = 1 << 17;
// Count stock cells with complete product bounds and quantity choices
// in the joint search against a single allowance.
const JOINT_WORK: usize = (1 << 21) + (1 << 18);

struct Window {
    lo: usize,
    hi: usize,
    fee: i64,
    unit: i64,
}

impl Window {
    // At demand plus closing stock r, eligible opening stocks s lie
    // in [r-hi, r-lo]. Each enters and leaves the deque at most once.
    // Rank them by opening cost minus unit*s. Compare by differences
    // to avoid evaluating a fee outside its production interval.
    fn apply(
        &self,
        demand: usize,
        from: &[i64],
        to: &mut [i64],
        pred: &mut [u16],
        queue: &mut [u16],
    ) {
        if self.lo > self.hi {
            return;
        }

        let (mut front, mut tail, mut next) = (0, 0, 0);

        for (end, value) in to.iter_mut().enumerate() {
            let r = demand + end;
            let first = r.saturating_sub(self.hi);

            if front < tail && usize::from(queue[front]) < first {
                front += 1;
            }

            next = next.max(first);

            while next < from.len() && next + self.lo <= r {
                if from[next] < INF {
                    while front < tail {
                        let s = usize::from(queue[tail - 1]);

                        if from[s] + self.unit * ((next - s) as i64) < from[next] {
                            break;
                        }

                        tail -= 1;
                    }
                    queue[tail] = next as u16;
                    tail += 1;
                }
                next += 1;
            }

            if front < tail {
                let s = usize::from(queue[front]);
                let cost = from[s] + self.unit * (r - s) as i64 + self.fee;

                if cost < *value {
                    *value = cost;
                    pred[end] = s as u16;
                }
            }
        }
    }
}

struct Plan {
    load: [u32; PERIODS],
    amounts: Vec<u16>,
}

fn usage(lot: &Lot, q: u16) -> u32 {
    if q == 0 { 0 } else { u32::from(q) + lot.time }
}

impl Plan {
    fn replace(&mut self, model: &Model, j: usize, orders: &[u16]) -> bool {
        let n = model.capacity.len();
        let mut changed = false;

        for (t, &q) in orders[..n].iter().enumerate() {
            let i = j * n + t;
            let lot = &model.lots[i];
            let old = self.amounts[i];
            self.load[t] = self.load[t] - usage(lot, old) + usage(lot, q);
            changed |= old != q;
            self.amounts[i] = q;
        }
        changed
    }

    fn feasible(&self, model: &Model) -> bool {
        self.load
            .iter()
            .zip(&model.capacity)
            .all(|(&load, &room)| load <= room)
    }

    fn write(&self, model: &Model, x: &mut [f64]) {
        let mut stock = 0;

        for (lot, &q) in model.lots.iter().zip(&self.amounts) {
            stock = stock + u32::from(q) - lot.stage.data[0];
            lot.stage.assign(x, u32::from(q), stock);
        }
        debug_assert_eq!(stock, 0);
    }
}

struct Scratch {
    rows: Vec<i64>,
    indices: Vec<u16>,
    orders: [u16; PERIODS],
    compact: bool,
}

fn max_width(model: &Model) -> usize {
    4096.min(CELLS / model.lots.len())
}

pub(super) fn clipped(model: &Model) -> bool {
    let width = max_width(model);
    model
        .lots
        .iter()
        .any(|lot| lot.stage.data[5] as usize >= width)
}

impl Scratch {
    fn new(model: &Model) -> Self {
        // This truncation is only a primal heuristic. Its costs never
        // enter a lower bound or an infeasibility decision.
        // Reuse two cost rows for every path. Pack predecessor
        // indices by actual row width and keep only the largest path.
        let cap = max_width(model);
        let mut width = 1;
        let mut longest = 0;

        for path in model.lots.chunks_exact(model.capacity.len()) {
            let mut cells = 0;

            for lot in path {
                let size = cap.min(1 + lot.stage.data[5] as usize);
                width = width.max(size);
                cells += size;
            }
            longest = longest.max(cells);
        }

        Self {
            rows: vec![0; 2 * width],
            indices: vec![0; width + longest],
            orders: [0; PERIODS],
            compact: trace::compact(model),
        }
    }

    fn width(&self) -> usize {
        self.rows.len() / 2
    }

    fn price(
        &mut self,
        model: &Model,
        j: usize,
        plan: &Plan,
        tolls: &[i64],
        penalty: Option<i64>,
        history: Option<&mut [i64]>,
    ) -> Option<i64> {
        let n = model.capacity.len();
        let path = &model.lots[j * n..][..n];
        let amounts = &plan.amounts[j * n..][..n];
        self.minimize(path, history, |t, lot| {
            let [_, limit, setup, unit, _, _] = lot.stage.data;
            let others = plan.load[t] - usage(lot, amounts[t]);
            let free = model.capacity[t].saturating_sub(others);
            let room = if penalty == Some(0) {
                limit
            } else {
                limit.min(free.saturating_sub(lot.time))
            } as usize;

            let toll = if penalty.is_some() { tolls[t] } else { 0 };
            let unit = SCALE * i64::from(unit) + toll;
            let fee = SCALE * i64::from(setup) + toll * i64::from(lot.time);

            let normal = Window {
                lo: 0,
                hi: room,
                unit,
                fee,
            };

            // For q above the free interval the surcharge is
            // rate*(q + setup time - remaining line time).
            let excess = penalty.map(|rate| Window {
                lo: room + 1,
                hi: limit as usize,
                unit: unit + rate,
                fee: fee + rate * (i64::from(lot.time) - i64::from(free)),
            });

            (normal, excess)
        })
    }

    // Minimize one path with one or two consecutive affine segments
    // of order costs. A permitted zero order pays no setup or toll.
    fn minimize(
        &mut self,
        path: &[Lot],
        mut history: Option<&mut [i64]>,
        windows: impl Fn(usize, &Lot) -> (Window, Option<Window>),
    ) -> Option<i64> {
        let stride = self.width();
        let (mut before, mut after) = self.rows.split_at_mut(stride);
        let (queue, pred) = self.indices.split_at_mut(stride);
        let mut used = 0;
        let mut width = 1;
        before[0] = 0;

        for (t, lot) in path.iter().enumerate() {
            let [d, _, _, _, hold, max_stock] = lot.stage.data;
            let (mut normal, excess) = windows(t, lot);
            let from = &before[..width];
            width = stride.min(1 + max_stock as usize);
            let row = &mut after[..width];
            let back = &mut pred[used..][..width];
            used += width;
            let demand = d as usize;

            if normal.lo == 0 {
                for (end, v) in row.iter_mut().enumerate() {
                    let required = demand + end;
                    *v = from.get(required).copied().unwrap_or(INF);
                    back[end] = required as u16;
                }

                normal.lo = 1;
            } else {
                row.fill(INF);
            }
            normal.apply(demand, from, row, back, queue);

            if let Some(window) = excess {
                window.apply(demand, from, row, back, queue);
            }

            for (end, v) in row.iter_mut().enumerate() {
                *v += SCALE * i64::from(hold) * end as i64;
            }
            if let Some(prefix) = &mut history {
                prefix[used - width..used].copy_from_slice(row);
            }

            std::mem::swap(&mut before, &mut after);
        }

        if before[0] >= INF {
            return None;
        }

        // A prefix table already contains every path price. Otherwise
        // retain just one product at a time for the caller to consume.
        if history.is_some() {
            return Some(before[0]);
        }

        let mut end = 0;

        for t in (0..path.len()).rev() {
            used -= stride.min(1 + path[t].stage.data[5] as usize);
            let s = usize::from(pred[used + end]);
            self.orders[t] = (end + path[t].stage.data[0] as usize - s) as u16;
            end = s;
        }
        debug_assert_eq!(end, 0);

        Some(before[0])
    }
}

// Scale the penalty schedule with the holding cost and the setup charge
// per unit demanded. The last passes minimize the true cost with the
// other orders fixed.
fn rate(model: &Model) -> i64 {
    let (mut holding, mut fees, mut units) = (0, 0, 0);

    for lot in &model.lots {
        holding += i64::from(lot.stage.data[4]);
        fees += i64::from(lot.stage.data[2]);
        units += i64::from(lot.stage.data[0]);
    }
    (SCALE * holding / model.lots.len() as i64 + SCALE * fees / (8 * units.max(1)))
        .clamp(1, 65535 * SCALE)
}

pub(super) fn schedule(
    model: &Model,
    tolls: &mut [i64],
    lower: &mut i64,
    ceiling: Option<i64>,
    x: &mut [f64],
    stop: &impl Fn() -> bool,
) -> bool {
    if stop() {
        return false;
    }

    let n = model.capacity.len();
    let m = model.lots.len() / n;
    let mut list = [0; PRODUCTS];
    let order = &mut list[..m];

    for (j, id) in order.iter_mut().enumerate() {
        *id = j;
    }

    // Column numbering and row order should not decide who goes first.
    order.sort_unstable_by(|&a, &b| {
        let key = |j: usize| {
            model.lots[j * n..][..n]
                .iter()
                .map(|lot| (lot.stage.data, lot.time))
        };
        key(a).cmp(key(b))
    });

    let mut work = Scratch::new(model);
    let mut plan = Plan {
        load: [0; PERIODS],
        amounts: vec![0; model.lots.len()],
    };

    let publish = |plan: &Plan, x: &mut [f64]| {
        if let Some(value) = ceiling {
            let cost: i64 = (0..m).map(|j| plan.cost(model, j)).sum();

            if cost >= value * SCALE {
                return false;
            }
        }

        plan.write(model, x);
        true
    };

    let unit = rate(model);
    let mut feasible = false;

    for penalty in [
        Some(0),
        Some(unit / 16),
        Some(unit / 4),
        Some(unit),
        Some(4 * unit),
        Some(16 * unit),
        None,
        None,
    ] {
        if feasible && penalty.is_some() {
            continue;
        }

        let mut changed = false;

        for &j in order.iter() {
            if stop() {
                return feasible && publish(&plan, x);
            }

            match work.price(model, j, &plan, tolls, penalty, None) {
                Some(_) => changed |= plan.replace(model, j, &work.orders),
                None if penalty.is_some() => return false,
                None => {}
            }
        }
        feasible = plan.feasible(model);

        if penalty.is_none() && !changed {
            break;
        }

        order.rotate_left(1);
    }
    let improved = feasible && publish(&plan, x);

    // A prior schedule is passed only for clipped inventory tables.
    // In that case this is a primal heuristic and none of the
    // table-based proofs can use the incomplete rows.
    if ceiling.is_some() {
        return improved;
    }

    *lower = support::lower(model, &plan, tolls, order, &mut work, *lower, stop);
    conflicts::improve((&mut work, &mut plan), model, tolls, order, lower, x, stop) || improved
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn product_order_preserves_tolls_and_work() {
        use super::super::tests::{line, value};
        use std::cell::Cell;

        for seed in 0..64 {
            let solve = |order: [u32; 3]| {
                let mut model = line(vec![12; 5], 3, |j, t| {
                    let v = seed * 23 + order[j] * 13 + t as u32 * 7;
                    (
                        [
                            1 + v % 3,
                            6,
                            (v * 13) % 31,
                            (v * 17) % 11,
                            v % 4,
                            if t == 4 { 0 } else { 4 },
                        ],
                        v % 2,
                    )
                });
                model.tighten().unwrap();

                let mut tolls = [0; 5];
                let mut lower = 0;
                let mut x = [0.; 45];
                let checks = Cell::new(0);
                let found = schedule(&model, &mut tolls, &mut lower, None, &mut x, &|| {
                    checks.set(checks.get() + 1);
                    false
                });

                (tolls, lower, found.then(|| value(&model, &x)), checks.get())
            };
            let expected = solve([0, 1, 2]);
            assert_eq!(solve([1, 2, 0]), expected);
            assert_eq!(solve([2, 1, 0]), expected);
        }
    }

    #[test]
    fn both_affine_segments_match_enumerating_every_production_amount() {
        let mut from = [0; 16];
        let mut queue = [0; 16];
        let mut pred = [0; 19];

        for d in 0..7 {
            for (s, v) in from.iter_mut().enumerate() {
                *v = if (s + d) % 5 == 0 {
                    INF
                } else {
                    ((17 * s + 21 * d) % 23) as i64
                };
            }

            for room in 0..=12 {
                for max in 1..=12 {
                    let mut to = [INF; 19];
                    let price = |q: usize| 6 + 3 * q as i64 + 7 * q.saturating_sub(room) as i64;
                    Window {
                        lo: 1,
                        hi: room.min(max),
                        unit: 3,
                        fee: 6,
                    }
                    .apply(d, &from, &mut to, &mut pred, &mut queue);
                    Window {
                        lo: room + 1,
                        hi: max,
                        unit: 10,
                        fee: 6 - 7 * room as i64,
                    }
                    .apply(d, &from, &mut to, &mut pred, &mut queue);

                    for (end, &best) in to.iter().enumerate() {
                        let r = end + d;
                        let expected = (1..=max.min(r))
                            .filter_map(|q| {
                                from.get(r - q).filter(|&&c| c < INF).map(|&c| c + price(q))
                            })
                            .min()
                            .unwrap_or(INF);
                        assert_eq!(best, expected);

                        if best < INF {
                            let s = usize::from(pred[end]);
                            assert_eq!(from[s] + price(r - s), best);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn clipping_is_never_used_for_the_bound() {
        use crate::pdlp::milp::flow::Stage;
        // With only two stock slots we must reorder instead of
        // making all demand in the cheap first period.
        let mut model = Model {
            capacity: vec![4, 4],
            lots: vec![],
        };

        for j in 0..4 {
            model.lots.push(Lot {
                stage: Stage {
                    produce: j,
                    switch: j + 4,
                    stock: None,
                    data: if j % 2 == 0 {
                        [0, 2, 0, 0, 0, 2]
                    } else {
                        [2, 2, 0, 5, 0, 0]
                    },
                },
                time: 0,
            });
        }
        let mut work = Scratch::new(&model);
        let mut tolls = [0; 2];
        let mut plan = Plan {
            load: [0; PERIODS],
            amounts: vec![0, 2, 0, 2],
        };
        plan.load[1] = 4;
        work.rows.truncate(4);
        // Pricing this truncated table would falsely exclude cost zero.
        assert_eq!(
            support::lower(&model, &plan, &mut tolls, &[0, 1], &mut work, 0, &|| false),
            0
        );
    }
}
