//! Joint inventory states for short or tightly bounded product lines.
//! Index the stock vector in mixed radix. Keep two adjacent cost rows
//! and one predecessor index per state for the whole horizon.

use super::{Model, PERIODS, PRODUCTS};

const STATES: usize = 1 << 14;
const WORK: usize = 1 << 20;
const INF: u64 = u64::MAX;

fn decode(model: &Model, t: usize, mut state: usize, stock: &mut [u32]) {
    for (j, v) in stock.iter_mut().enumerate() {
        let width = model.at(j, t).stage.data[5] as usize + 1;
        *v = (state % width) as u32;
        state /= width;
    }
}

// One product can ship at most 65535 units over the horizon, with
// unit and holding charges at most 65535 and setup fees at most 2^23.
// Across 64 periods and 32 products every attainable cost fits in 44 bits.
struct Moves<'a> {
    model: &'a Model,
    t: usize,
    start: &'a [u32],
    from: u16,
    costs: &'a mut [u64],
    back: &'a mut [u16],
}

impl Moves<'_> {
    // Enumerate only orders that can fit in the remaining line time.
    // The closing inventory determines one digit of the successor.
    fn extend(&mut self, j: usize, left: u32, cost: u64, index: usize, stride: usize) {
        let lot = self.model.at(j, self.t);
        let [d, limit, setup, unit, hold, largest] = lot.stage.data;
        let stock = self.start[j];
        let first = d.saturating_sub(stock);
        let Some(room_for_stock) = (d + largest).checked_sub(stock) else {
            return;
        };
        let last = room_for_stock.min(limit).min(left.saturating_sub(lot.time));

        for q in first..=last {
            let end = stock + q - d;
            let position = index + stride * end as usize;
            let mut value = cost + u64::from(hold) * u64::from(end);
            let mut room = left;

            if q != 0 {
                room -= q + lot.time;
                value += u64::from(setup) + u64::from(unit) * u64::from(q);
            }
            if j + 1 < self.start.len() {
                self.extend(
                    j + 1,
                    room,
                    value,
                    position,
                    stride * (largest as usize + 1),
                );
            } else if value < self.costs[position] {
                self.costs[position] = value;
                self.back[position] = self.from;
            }
        }
    }
}

pub(super) fn solve(model: &Model, x: &mut [f64], stop: &impl Fn() -> bool) -> Option<u64> {
    let n = model.capacity.len();
    let m = model.lots.len() / n;
    let mut widths = [1; PERIODS + 1];
    let mut states = 0;
    let mut budget = WORK;

    for t in 0..n {
        let mut width = 1;

        for j in 0..m {
            width *= 1 + model.at(j, t).stage.data[5] as usize;

            if width > STATES - states {
                return None;
            }
        }
        budget = budget.checked_sub(width * widths[t] * m)?;
        widths[t + 1] = width;
        states += width;
    }

    // Alternate between the two ends of one buffer. Consecutive
    // rows cannot overlap when it spans the largest adjacent pair.
    let cells = widths[..=n].windows(2).map(|w| w[0] + w[1]).max()?;

    let mut back = vec![0u16; states];

    let mut costs = vec![INF; cells];
    let mut prev = [0; PRODUCTS];
    let mut end = [0; PRODUCTS];
    let mut offset = 0;
    costs[0] = 0;

    for t in 0..n {
        let (before, row) = if t.is_multiple_of(2) {
            let (left, right) = costs.split_at_mut(cells - widths[t + 1]);
            (&left[..widths[t]], right)
        } else {
            let (left, right) = costs.split_at_mut(cells - widths[t]);
            (&right[..], &mut left[..widths[t + 1]])
        };
        row.fill(INF);

        for (i, &price) in before.iter().enumerate() {
            if price == INF {
                continue;
            }

            if stop() {
                return None;
            }

            if t > 0 {
                decode(model, t - 1, i, &mut prev[..m]);
            }

            Moves {
                model,
                t,
                start: &prev[..m],
                from: i as u16,
                costs: row,
                back: &mut back[offset..],
            }
            .extend(0, model.capacity[t], price, 0, 1);
        }

        offset += row.len();
    }

    let best = costs[if n.is_multiple_of(2) {
        0
    } else {
        cells - widths[n]
    }];

    if best == INF || stop() {
        return None;
    }

    let mut k = 0;

    for t in (0..n).rev() {
        offset -= widths[t + 1];
        decode(model, t, k, &mut end[..m]);
        k = usize::from(back[offset + k]);
        prev.fill(0);

        if t > 0 {
            decode(model, t - 1, k, &mut prev[..m]);
        }
        for j in 0..m {
            let stage = &model.at(j, t).stage;
            let made = stage.data[0] + end[j] - prev[j];
            stage.assign(x, made, end[j]);
        }
    }

    Some(best)
}
