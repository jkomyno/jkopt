//! Recover stock decisions from priced paths. First try to meet a
//! price bound when the plan is missing or several prices interact.
//! On compact problems, an interrupted conflict search can instead
//! ask for all strictly cheaper plans. Search from the last date.
//! A transition pays its excess over the best prefix to the same closing
//! stock. Charge for unused priced capacity once per date. These charges
//! are nonnegative and telescope to the true cost minus the starting
//! price bound. A better suffix with the same stocks can reuse any
//! feasible prefix.

use super::{INF, Model, PRODUCTS, Plan, SCALE, Scratch};

const LOTS: usize = 256;
const CELLS: usize = 1 << 15;
// A prime bucket count keeps the date stride coprime to the table.
// Retain two exact labels per bucket in less than 24 KiB.
const BUCKETS: usize = 1021;
const _: () = assert!(WORK <= u32::MAX as usize / super::PERIODS);
// Reserve one third of the shared work budget to finish compact
// searches. For an early attempt there, allow just one table of
// transitions. Large stock ranges get only the early attempt.
pub(super) const WORK: usize = super::JOINT_WORK / 3;
pub(super) const PROBE: usize = 1 << 18;

#[derive(Clone, Copy)]
pub(super) enum Pass {
    Recover,
    Finish,
}

impl Pass {
    pub(super) fn budget(self, compact: bool) -> usize {
        match self {
            Self::Recover if compact => CELLS,
            Self::Recover => PROBE,
            Self::Finish => WORK,
        }
    }
}

// One sweep visiting every joint stock at each date must process
// at least one transition per product and stock vector. If even
// that exceeds the budget, prefer individual order conflicts.
pub(super) fn compact(model: &Model) -> bool {
    if model.lots.len() > LOTS {
        return false;
    }

    let n = model.capacity.len();
    let mut budget = WORK / (model.lots.len() / n);
    let mut cells = CELLS;

    for t in 0..n {
        let mut states = 1usize;

        for path in model.lots.chunks_exact(n) {
            let width = 1 + path[t].stage.data[5] as usize;
            states = states.saturating_mul(width);

            if states > budget || width > cells {
                return false;
            }
            cells -= width;
        }
        budget -= states;
    }
    true
}

type Bucket = ([u32; 2], [i64; 2]);

struct Trace<'a> {
    model: &'a Model,
    tolls: &'a [i64],
    order: &'a [usize],
    prefix: &'a [i64],
    offset: [usize; LOTS],
    end: [u16; PRODUCTS],
    path: [u16; LOTS],
    best: [u16; LOTS],
    ceiling: i64,
    goal: i64,
    seen: Option<[Bucket; BUCKETS]>,
    fuel: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Trace<'_> {
    // At a date boundary no part of the next line is booked. The stock
    // vector and date determine every remaining choice. Check the exact
    // packed key on a hit. Collisions only evict old entries.
    fn dominated(&mut self, t: usize, paid: i64) -> bool {
        let Some(seen) = &mut self.seen else {
            return false;
        };
        // A date has at most WORK joint states. Encode its stocks
        // in mixed radix, then append the date and reserve zero.
        let n = self.tolls.len();
        let mut state = 0;

        for &j in self.order {
            let width = self.model.lots[j * n + t].stage.data[5] + 1;
            state = state * width + u32::from(self.end[j]);
        }
        let key = state * n as u32 + t as u32 + 1;
        let (keys, costs) = &mut seen[key as usize % BUCKETS];

        if (keys[0] == key && costs[0] <= paid) || (keys[1] == key && costs[1] <= paid) {
            return true;
        }
        if keys[0] != key {
            keys[1] = keys[0];
            costs[1] = costs[0];
        }
        keys[0] = key;
        costs[0] = paid;
        false
    }

    // One frame per lot at most. A true result has reached the global
    // bound. False excludes cheaper completions. None means interrupted.
    fn visit(&mut self, t: usize, pos: usize, free: u32, paid: i64) -> Option<bool> {
        if pos == 0 && self.dominated(t, paid) {
            return Some(false);
        }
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
        let closing = pos + 1 == self.order.len();
        let toll = self.tolls[t];
        let prior = if t == 0 {
            &[0_i64][..]
        } else {
            &self.prefix[self.offset[index - 1]..]
        };

        let load = |q| if q > 0 { q + lot.time } else { 0 };
        let cost = |q: u32| {
            let start = prior[(required - q) as usize];
            let line = if closing { free } else { load(q) };
            let production =
                i64::from(unit) * i64::from(q) + if q > 0 { i64::from(setup) } else { 0 };
            start + SCALE * (production + i64::from(hold) * i64::from(end)) + toll * i64::from(line)
        };

        // Try the cheapest order first. A better plan saves at least
        // one whole cost unit. Record the span still within that budget
        // so a forced choice never needs a second scan.
        let limit = (self.ceiling - SCALE - paid + priced).min(INF - 1);
        let mut cheapest = first;
        let mut minimum = INF;
        let mut begin = last;
        let mut finish = first;

        for q in first..=last {
            let total = cost(q);

            if total <= limit {
                begin = begin.min(q);
                finish = q;

                if total < minimum {
                    cheapest = q;
                    minimum = total;
                }
            }
        }

        if minimum == INF {
            return Some(false);
        }

        // Costs need not be monotone inside the span. Check them
        // again against the latest incumbent after each recursion.
        let others = (begin..=finish)
            .filter(|&q| q != cheapest)
            .map(|q| (q, cost(q)));

        for (q, total) in std::iter::once((cheapest, minimum)).chain(others) {
            if total >= INF {
                continue;
            }
            debug_assert!(total >= priced);
            let next = paid + (total - priced);

            if next > self.ceiling - SCALE {
                continue;
            }
            self.path[index] = q as u16;

            if closing && t == 0 {
                debug_assert!(next >= self.goal && next % SCALE == 0);
                self.ceiling = next;
                self.best = self.path;
                return Some(next == self.goal);
            }

            self.end[j] = (required - q) as u16;
            let done = if closing {
                self.visit(t - 1, 0, self.model.capacity[t - 1], next)?
            } else {
                self.visit(t, pos + 1, free - load(q), next)?
            };
            self.end[j] = end;

            if done {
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
    (pass, ceiling, x): (Pass, i64, &mut [f64]),
    stop: &impl Fn() -> bool,
) -> bool {
    let n = tolls.len();
    let m = order.len();
    let mut offset = [0; LOTS];
    let mut cells = 0;

    if model.lots.len() > LOTS || *lower * SCALE >= ceiling || stop() {
        return false;
    }
    for (i, lot) in model.lots.iter().enumerate() {
        let stock = lot.stage.data[5];
        let width = 1 + stock as usize;

        if width > work.width() {
            return false;
        }

        offset[i] = cells;
        cells += width;
    }

    if cells > CELLS || (matches!(pass, Pass::Finish) && !work.compact) {
        return false;
    }

    // Typical price paths fit in 8 KiB. Larger tables still pay
    // for exactly the reachable prefix entries.
    let mut local = [0_i64; 1024];
    let mut large;
    let prefix = if cells <= local.len() {
        &mut local[..cells]
    } else {
        large = vec![0; cells];
        &mut large[..]
    };

    let mut price = 0;

    for j in 0..m {
        let Some(cost) = work.price(
            model,
            j,
            plan,
            tolls,
            Some(0),
            Some(&mut prefix[offset[j * n]..]),
        ) else {
            return false;
        };
        price += cost;
    }
    for (t, &limit) in model.capacity.iter().enumerate() {
        price -= tolls[t] * i64::from(limit);
    }

    *lower = (*lower).max((price + SCALE - 1) / SCALE);

    if *lower * SCALE >= ceiling {
        return false;
    }

    let mut search = Trace {
        model,
        tolls,
        order,
        prefix,
        offset,
        end: [0; PRODUCTS],
        path: [0; LOTS],
        best: [0; LOTS],
        goal: *lower * SCALE,
        ceiling,
        seen: matches!(pass, Pass::Finish).then(|| [([0; 2], [0; 2]); BUCKETS]),
        fuel: pass.budget(work.compact),
        stop,
    };

    // A recovery probe starts at the first possible integral value.
    // Double the span only after excluding every cheaper plan. Keep
    // labels within a single cutoff, since a wider cutoff could allow
    // a completion that was excluded before.
    let mut span = SCALE;

    loop {
        let limit = match pass {
            Pass::Recover => ceiling.min(search.goal + span),
            Pass::Finish => ceiling,
        };
        search.ceiling = limit;

        if search
            .visit(n - 1, 0, model.capacity[n - 1], price)
            .is_none()
            || search.ceiling == INF
        {
            return false;
        }

        *lower = search.ceiling / SCALE;

        if search.ceiling < limit {
            break;
        }
        if limit == ceiling {
            return false;
        }

        span = (span * 2).min(INF / 2);
        search.goal = limit;
    }

    for (j, quantities) in search.best[..model.lots.len()].chunks_exact(n).enumerate() {
        plan.replace(model, j, quantities);
    }
    plan.write(model, x);
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::milp::flow::{
        Stage,
        shared::{
            Lot, PERIODS, stock,
            tests::{line, value},
        },
    };
    use std::cell::Cell;

    #[test]
    fn small_and_large_history_buffers_keep_product_offsets_separate() {
        // Two products and two nonterminal stocks can fall on either
        // side of the inline prefix length. Each date needs both lots.
        for stock in [254, 255, 256] {
            let model = line(vec![2; 3], 2, |j, t| {
                (
                    [1, 1, j as u32 + 2, 3, 1, if t == 2 { 0 } else { stock }],
                    0,
                )
            });

            let mut plan = Plan {
                load: [0; PERIODS],
                amounts: vec![0; 6],
            };

            let mut x = [0.; 18];
            let mut lower = 0;
            assert!(improve(
                (&mut Scratch::new(&model), &mut plan),
                &model,
                &[11, 0, 49],
                &[1, 0],
                &mut lower,
                (Pass::Recover, INF, &mut x),
                &|| false
            ));
            assert_eq!(lower, 33);
            assert_eq!(value(&model, &x), 33);
        }
    }

    #[test]
    fn large_joint_layers_leave_the_work_for_individual_orders() {
        let model = line(vec![600; 3], 8, |_, t| {
            ([1, 20, 1, 1, 0, if t == 2 { 0 } else { 19 }], 0)
        });
        assert!(!compact(&model));
    }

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

            for pass in [Pass::Recover, Pass::Finish] {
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
                        (pass, INF, &mut x),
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
                            cost +=
                                q * f64::from(unit) + on * f64::from(setup) + end * f64::from(hold);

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
        }
        assert_eq!(verified, 384);
    }

    #[test]
    fn stock_labels_keep_the_best_suffix_with_fractional_tolls_and_an_incumbent() {
        let mut seed = 801_939u32;
        let mut draw = |range| {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (seed >> 8) % range
        };

        let (mut verified, mut improved, mut tight) = (0, 0, 0);

        for case in 0..512 {
            let n = 2 + draw(5) as usize;
            let m = 2 + draw(3) as usize;
            let mut model = line(vec![0; n], m, |_, t| {
                let d = draw(4);
                (
                    [
                        d,
                        d + draw(4),
                        draw(40),
                        draw(15),
                        draw(5),
                        if t + 1 == n { 0 } else { draw(4) },
                    ],
                    draw(4),
                )
            });

            let mut plan = Plan {
                load: [0; PERIODS],
                amounts: vec![0; model.lots.len()],
            };

            for j in 0..m {
                let due: Vec<_> = (0..n)
                    .map(|t| model.at(j, t).stage.data[0] as u16)
                    .collect();
                plan.replace(&model, j, &due);
            }

            for (cap, &used) in model.capacity.iter_mut().zip(&plan.load) {
                *cap = used + draw(3);
            }

            let mut x = vec![0.; n * m * 3];
            let Some(optimum) = stock::solve(&model, &mut x, &|| false) else {
                continue;
            };
            let optimum = optimum as i64;

            plan.write(&model, &mut x);
            let ceiling = value(&model, &x);
            let mut order: Vec<_> = (0..m).collect();

            if case % 2 == 0 {
                order.reverse();
            }

            let tolls: Vec<_> = (0..n).map(|_| i64::from(draw(12 * SCALE as u32))).collect();
            let mut lower = 0;
            let found = improve(
                (&mut Scratch::new(&model), &mut plan),
                &model,
                &tolls,
                &order,
                &mut lower,
                (Pass::Finish, ceiling * SCALE, &mut x),
                &|| false,
            );
            assert_eq!(found, ceiling > optimum);
            assert_eq!(value(&model, &x), optimum);
            assert_eq!(lower, optimum);
            verified += 1;
            improved += usize::from(found);
            tight += usize::from(!found);
        }
        assert!(verified > 300 && improved > 40 && tight > 40);
    }
}
