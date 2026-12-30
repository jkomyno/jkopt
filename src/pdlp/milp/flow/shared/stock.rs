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
// unit, setup and holding charges at most 65535. Across 64 periods
// and 32 products every attainable cost fits in 44 bits.
fn cost(model: &Model, t: usize, from: &[u32], to: &[u32]) -> Option<u64> {
    let mut left = model.capacity[t];
    let mut value = 0;
    for (j, (&start, &end)) in from.iter().zip(to).enumerate() {
        let lot = model.at(j, t);
        let [d, limit, setup, unit, hold, _] = lot.stage.data;
        let q = (d + end).checked_sub(start)?;

        if q > limit {
            return None;
        }
        if q != 0 {
            left = left.checked_sub(q + lot.time)?;
            value += u64::from(setup) + u64::from(q) * u64::from(unit);
        }
        value += u64::from(hold) * u64::from(end);
    }
    Some(value)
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

    let largest = *widths.iter().max()?;
    let mut back = vec![0u16; states];
    let mut before = vec![INF; largest];
    let mut after = vec![INF; largest];
    let mut prev = [0; PRODUCTS];
    let mut end = [0; PRODUCTS];
    let mut offset = 0;
    before[0] = 0;

    for t in 0..n {
        let row = &mut after[..widths[t + 1]];
        row.fill(INF);

        for (i, &price) in before[..widths[t]].iter().enumerate() {
            if price == INF {
                continue;
            }
            if stop() {
                return None;
            }
            if t > 0 {
                decode(model, t - 1, i, &mut prev[..m]);
            }

            for (k, best) in row.iter_mut().enumerate() {
                if price >= *best {
                    continue;
                }

                decode(model, t, k, &mut end[..m]);
                if let Some(extra) = cost(model, t, &prev[..m], &end[..m])
                    && price + extra < *best
                {
                    *best = price + extra;
                    back[offset + k] = i as u16;
                }
            }
        }

        offset += row.len();
        std::mem::swap(&mut before, &mut after);
    }

    let best = before[0];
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
