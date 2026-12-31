//! Exact fixed-charge production costs on intervals of integer stock.
//! For demand d and closing stock t, let r = d + t. Previous stock s
//! must lie in [r - capacity, r]. On a piece where the previous cost
//! F(s) is affine, so is F(s) - unit*s. Its minimum is at an endpoint.
//! Sliding either endpoint inside a piece gives a full or empty order.
//! All stationary endpoints give lines with the same slope, so we need
//! just the cheapest one between consecutive changes of piece.

use super::{Flow, INF, Stage};

#[derive(Clone, Copy, Default)]
struct Piece {
    start: u16,
    end: u16,
    cost: u32,
    slope: u32,
}

// Flow::fits bounds every reachable cost by INF. A merge can
// extrapolate a single step further. A slope is at most one unit
// price plus one holding charge per stage, each at most 65535.
impl Piece {
    fn at(self, x: u32) -> u32 {
        self.cost + (x - u32::from(self.start)) * self.slope
    }
}

struct Row<'a> {
    slots: &'a mut [Piece],
    used: usize,
}

impl Row<'_> {
    fn push(&mut self, start: u32, end: u32, cost: u32, slope: u32) -> Option<()> {
        if self.used > 0 {
            let prev = &mut self.slots[self.used - 1];

            if prev.slope == slope && prev.at(start) == cost {
                prev.end = end as u16;
                return Some(());
            }
        }

        *self.slots.get_mut(self.used)? = Piece {
            start: start as u16,
            end: end as u16,
            cost,
            slope,
        };
        self.used += 1;
        Some(())
    }

    // The lines all give the price at the current r. From the least
    // value (then least slope) jump to the earliest integer crossing.
    fn append(
        &mut self,
        d: u32,
        hold: u32,
        mut r: u32,
        end: u32,
        mut lines: [(u32, u32); 3],
    ) -> Option<()> {
        loop {
            let (cost, slope) = *lines.iter().min()?;
            let mut size = end + 1 - r;

            for &(v, a) in &lines {
                if a < slope && v != INF {
                    size = size.min((v - cost).div_ceil(slope - a));
                }
            }

            let t = r - d;
            self.push(t, t + size - 1, cost + hold * t, slope + hold)?;
            r += size;

            if r > end {
                return Some(());
            }

            for (v, a) in &mut lines {
                *v += *a * size;
            }
        }
    }

    fn extend(&mut self, prev: &[Piece], stage: &Stage, upper: u32) -> Option<()> {
        let [d, cap, fixed, unit, hold, _] = stage.data;
        let mut r = d;
        let (mut first, mut last) = (0, 0);
        let max_stock = u32::from(prev.last()?.end);

        while r <= d + upper {
            while u32::from(prev[first].end) + cap < r {
                first += 1;
            }
            while last + 1 < prev.len() && u32::from(prev[last].end) < r {
                last += 1;
            }

            let mut lines = [(INF, 0); 3];
            let mut end = d + upper;
            let empty = r <= max_stock;

            if empty {
                let b = prev[last];
                lines[0] = (b.at(r), b.slope);
                end = end.min(u32::from(b.end));
            }

            let full = r >= cap;

            if full {
                let a = prev[first];
                lines[1] = (a.at(r - cap) + fixed + unit * cap, a.slope);
                end = end.min(u32::from(a.end) + cap);
            } else {
                end = end.min(cap - 1);
            }

            // The moving left and right endpoints already have lines.
            // At r itself, a setup cannot beat making nothing.
            let mut best = INF;

            for (j, &p) in prev.iter().enumerate().take(last + 1).skip(first) {
                let s = if p.slope >= unit {
                    if j == first && full {
                        continue;
                    }

                    u32::from(p.start)
                } else {
                    if j == last && empty {
                        continue;
                    }

                    u32::from(p.end)
                };
                best = best.min(p.at(s) + fixed + (r - s) * unit);
            }
            if best < INF {
                lines[2] = (best, unit);
            }
            self.append(d, hold, r, end, lines)?;
            r = end + 1;
        }
        Some(())
    }
}

fn recover(prev: &[Piece], stage: &Stage, stock: u32, cost: u32) -> Option<(u32, u32)> {
    let [d, cap, fixed, unit, hold, _] = stage.data;
    let r = d + stock;

    for &p in prev {
        let a = u32::from(p.start).max(r.saturating_sub(cap));
        let b = u32::from(p.end).min(r);

        if a > b {
            continue;
        }
        // The setup discontinuity at zero always needs the right
        // endpoint. Try smaller opening stocks first to resolve ties.
        for s in [a, b] {
            let price = p.at(s);

            if price + hold * stock + unit * (r - s) + if r > s { fixed } else { 0 } == cost {
                return Some((s, price));
            }
        }
    }
    None
}

// A fixed scratch area limits both work and memory. If the envelope
// fragments, let the ordinary stock table handle the whole input.
#[inline(never)]
pub(super) fn solve(flow: &Flow, n: usize, stop: &impl Fn() -> bool) -> Option<(Vec<f64>, u32)> {
    const SLOTS: usize = 320;
    if flow.stages.len() >= SLOTS {
        return None;
    }

    let mut arena = [Piece::default(); SLOTS];
    let mut size = 1;
    let mut begin = 0;

    for pair in flow.starts.windows(2) {
        let stages = &flow.stages[pair[0]..pair[1]];
        let mut left = stages.iter().map(|s| s.data[0]).sum::<u32>();

        for stage in stages {
            if stop() {
                return None;
            }

            let [d, cap, _, _, _, limit] = stage.data;
            left -= d;
            // Reachable closing stocks form an integer interval
            // starting at zero. Surplus beyond remaining demand
            // can be removed at its sources. Each path thus ends
            // in a singleton carrying its cost into the next path.
            let upper = (u32::from(arena[size - 1].end) + cap)
                .checked_sub(d)?
                .min(limit)
                .min(left);

            let (rows, slots) = arena.split_at_mut(size);
            let mut row = Row { slots, used: 0 };
            row.extend(&rows[begin..], stage, upper)?;
            begin = size;
            size += row.used;
        }
    }

    let optimum = arena[begin].cost;

    let mut x = vec![0.; n];
    let (mut price, mut stock) = (optimum, 0);

    for stage in flow.stages.iter().rev() {
        let end = begin;
        begin = arena[..end].iter().rposition(|piece| piece.start == 0)?;
        let (s, v) = recover(&arena[begin..end], stage, stock, price)?;
        stage.assign(&mut x, stage.data[0] + stock - s, stock);
        stock = s;
        price = v;
    }

    (stock == 0 && price == 0 && !stop()).then_some((x, optimum))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn stage(d: u32, cap: u32, fixed: u32, unit: u32, hold: u32) -> Stage {
        Stage {
            produce: 0,
            switch: 1,
            stock: Some(2),
            data: [d, cap, fixed, unit, hold, u16::MAX.into()],
        }
    }

    #[test]
    fn every_opening_stock_competes_at_each_crossing() {
        let mut draw = crate::pdlp::milp::random_index(2857891);

        for case in 0..1536 {
            let mut pieces = Vec::new();
            let mut first = 0;

            for _ in 0..1 + draw(10) {
                let end = first + draw(7) as u16;
                pieces.push(Piece {
                    start: first,
                    end,
                    cost: draw(130) as u32,
                    slope: draw(9) as u32,
                });
                first = end + 1;
            }
            let last = u32::from(first - 1);
            let cap = draw(25) as u32;
            let demand = draw(1 + (last + cap) as usize) as u32;
            let step = stage(demand, cap, draw(12) as u32, draw(9) as u32, draw(7) as u32);
            let [_, _, fixed, unit, hold, _] = step.data;
            let mut slots = [Piece::default(); 96];
            let mut row = Row {
                slots: &mut slots,
                used: 0,
            };
            row.extend(&pieces, &step, last + cap - demand).unwrap();

            let mut next = 0;

            for &piece in &row.slots[..row.used] {
                assert_eq!(u32::from(piece.start), next);

                for t in u32::from(piece.start)..=u32::from(piece.end) {
                    let r = demand + t;
                    let best = (r.saturating_sub(cap)..=r.min(last))
                        .map(|s| {
                            let v = pieces.iter().find(|p| u32::from(p.end) >= s).unwrap().at(s);
                            let cost =
                                v + unit * (r - s) + hold * t + if r == s { 0 } else { fixed };
                            (cost, s, v)
                        })
                        .min()
                        .unwrap();
                    assert_eq!(piece.at(t), best.0, "case {case}, stock {t}");
                    assert_eq!(recover(&pieces, &step, t, best.0), Some((best.1, best.2)));
                    next += 1;
                }
            }
            assert_eq!(next, last + cap - demand + 1);
        }
    }

    #[test]
    fn demand_plus_stock_can_exceed_sixteen_bits() {
        let max = u32::from(u16::MAX);
        let source = [Piece {
            start: 0,
            end: u16::MAX,
            cost: 0,
            slope: 3,
        }];

        let step = stage(max, max, 40_000, 2, 7);
        let mut slots = [Piece::default(); 4];
        let mut row = Row {
            slots: &mut slots,
            used: 0,
        };
        row.extend(&source, &step, max).unwrap();
        let best = 40_000 + 12 * max;
        assert_eq!(row.slots[row.used - 1].at(max), best);
        assert_eq!(recover(&source, &step, max, best), Some((max, 3 * max)));
        let mut empty = Row {
            slots: &mut [],
            used: 0,
        };
        assert_eq!(empty.extend(&source, &step, max), None);
    }
}
