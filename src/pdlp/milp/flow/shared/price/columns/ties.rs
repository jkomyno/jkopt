//! Match tied and nearly tied orders one date at a time.
//!
//! The extra cost of [t,u) is its price plus the cheapest suffix
//! at u minus the cheapest suffix at t. These differences telescope.
//! To reach the target, they and the tolls on unused capacity must
//! fit in the gap between the target and the priced lower bound.
//! Search only whole demand blocks. Failure says nothing about
//! schedules that split demand, or paths beyond the search budget.

use super::{Line, Lot, Model, PERIODS, PRODUCTS, orders};

#[derive(Debug, PartialEq, Eq)]
pub(super) enum Outcome {
    Found,
    Miss,
    Interrupted,
}

struct Search<'a> {
    model: &'a Model,
    tolls: &'a [i64],
    suffix: [[i64; PERIODS + 1]; PRODUCTS],
    loads: [(u16, u16); PERIODS * PRODUCTS],
    amounts: &'a mut [u32],
    target: i64,
    x: &'a mut [f64],
    stop: &'a dyn Fn() -> bool,
    remaining: usize,
}

// Include all arcs in the relaxed suffix distances. When building
// a point, respect the private limits too. Each new order must fit
// the gate and all intervening stock bounds. Skip an empty tail
// one date at a time to avoid enumerating the same order twice.
fn blocks(path: &[Lot], t: usize, mut visit: impl FnMut(usize, Line, u32, bool)) {
    let mut limit = path[t].stage.data[1];
    orders(path, t, |end, line| {
        let q = (line.load as u32).saturating_sub(path[t].time);
        let last = path[end - 1].stage.data;
        limit = limit.min(q + last[5]);
        visit(end, line, q, q <= limit && (end == t + 1 || last[0] != 0));
    });
}

impl Search<'_> {
    fn prepare(&mut self, budget: i64) -> bool {
        let n = self.tolls.len();

        for (j, p) in self.model.lots.chunks_exact(n).enumerate() {
            if (self.stop)() {
                return false;
            }
            let tail = &mut self.suffix[j];
            tail[n] = 0;

            for t in (0..n).rev() {
                let mut arcs = [(i64::MAX, 0u16); PERIODS];
                blocks(p, t, |end, line, _, valid| {
                    let cost = line.at(self.tolls[t]) + tail[end];
                    tail[t] = tail[t].min(cost);

                    if valid && line.load <= i64::from(self.model.capacity[t]) {
                        arcs[end - 1] = (cost, line.load as u16);
                    }
                });
                // Loads increase with the end of the block. The
                // range need only include affordable choices.
                let (lo, hi) = &mut self.loads[j * n + t];

                for &(cost, load) in &arcs[t..n] {
                    if cost <= tail[t] + budget {
                        *lo = (*lo).min(load);
                        *hi = load;
                    }
                }
            }
        }
        true
    }

    // Ready gives the first date not covered by an earlier order.
    // Scan in date order so each branch closes the previous date.
    // Recurse only at a genuine choice, with bounded depth and work.
    fn search(
        &mut self,
        start: usize,
        mut ready: [u8; PRODUCTS],
        mut room: u32,
        mut budget: i64,
        depth: usize,
    ) -> Outcome {
        let model = self.model;
        let n = self.tolls.len();
        let m = model.lots.len() / n;

        for i in start..model.lots.len() {
            let j = i % m;
            let t = i / m;

            if j == 0 {
                if t > 0 {
                    budget -= self.tolls[t - 1] * i64::from(room);

                    if budget < 0 {
                        return Outcome::Miss;
                    }
                }
                room = model.capacity[t];
            }
            self.amounts[j * n + t] = 0;

            if t < usize::from(ready[j]) {
                continue;
            }

            if self.remaining == 0 || depth > 128 {
                return Outcome::Miss;
            }
            if self.remaining.is_multiple_of(128) && (self.stop)() {
                return Outcome::Interrupted;
            }
            self.remaining -= 1;
            // Reserve the least the other products will use, and
            // charge for slack even their largest orders cannot fill.
            let mut low = 0;
            let mut high = 0;

            for (h, &date) in ready[..m].iter().enumerate().skip(j + 1) {
                if usize::from(date) <= t {
                    let (min, max) = self.loads[h * n + t];
                    low += u32::from(min);
                    high += u32::from(max);
                }
            }
            if room < low {
                return Outcome::Miss;
            }

            let mut next = None;
            let mut outcome = Outcome::Miss;
            blocks(&model.lots[j * n..][..n], t, |end, line, q, valid| {
                let load = line.load as u32;

                if outcome != Outcome::Miss || !valid || load + low > room {
                    return;
                }

                let tail = &self.suffix[j];
                let extra = line.at(self.tolls[t]) + tail[end] - tail[t];
                let unused = room.saturating_sub(load + high);

                if extra + self.tolls[t] * i64::from(unused) > budget {
                    return;
                }
                // Leave the last choice in the loop. Each child
                // writes only later entries of the trial schedule.
                if let Some((date, qty, left, allowance)) = next {
                    ready[j] = date;
                    self.amounts[j * n + t] = qty;
                    outcome = self.search(i + 1, ready, left, allowance, depth + 1);
                }
                next = Some((end as u8, q, room - load, budget - extra));
            });

            if outcome != Outcome::Miss {
                return outcome;
            }

            let Some((date, qty, left, allowance)) = next else {
                return Outcome::Miss;
            };
            ready[j] = date;
            self.amounts[j * n + t] = qty;
            room = left;
            budget = allowance;
        }

        if self
            .model
            .accept(self.amounts, self.target..=self.target, self.x)
            .is_some()
        {
            Outcome::Found
        } else {
            Outcome::Miss
        }
    }
}

pub(super) fn balance(
    model: &Model,
    tolls: &[i64],
    amounts: &mut [u32],
    (target, budget): (i64, i64),
    x: &mut [f64],
    stop: &impl Fn() -> bool,
    remaining: usize,
) -> Outcome {
    let mut search = Search {
        model,
        tolls,
        amounts,
        target,
        x,
        stop,
        suffix: [[i64::MAX; PERIODS + 1]; PRODUCTS],
        loads: [(u16::MAX, 0); PERIODS * PRODUCTS],
        remaining,
    };

    if !search.prepare(budget) {
        return Outcome::Interrupted;
    }
    search.search(0, [0; PRODUCTS], 0, budget, 0)
}
