//! Exchange intervals between two workers without changing any cover sum.
//! Read-only prices are shared across trials. Each trial owns its plans.

use super::{Incumbent, Problem};
mod compile;

const WIDTH: usize = 32;
#[repr(C)]
#[derive(Default, Clone, Copy)]
struct Plan {
    work: u32,
    shifts: [u8; WIDTH],
}

// The same block holds either 5^3 local prices or four rows of
// interval prices. Indices are offsets in a shared, read-only buffer.
type Block = [u16; 128];

#[repr(C)]
#[derive(Default)]
struct Prices {
    local: [u16; WIDTH],
    runs: [u16; 3 * WIDTH * WIDTH / 128],
    count: [u16; WIDTH],
    groups: [u32; 8],
}

impl Prices {
    fn run(&self, blocks: &[Block], kind: usize, start: usize, end: usize) -> i32 {
        let index = (kind * WIDTH + start) * WIDTH + end;
        let block = self.runs[index / 128];
        blocks[block as usize][index % 128] as i32
    }

    fn score(&self, blocks: &[Block], days: usize, p: &Plan) -> i32 {
        let mut score = self.count[p.work.count_ones() as usize] as i32;
        let mut edges = ((p.work ^ (p.work << 1)) & !1) | (1 << days);
        let mut start = 0;
        while edges != 0 {
            let end = edges.trailing_zeros() as usize;
            let rest = usize::from(p.work & (1 << start) == 0);
            score += self.run(blocks, rest, start, end);
            start = end;
            edges &= edges - 1;
        }
        let mut groups = self.groups.iter().enumerate().fold(0u32, |m, (g, &mask)| {
            m | (u32::from(mask & p.work != 0) << g)
        });
        while groups != 0 {
            let start = groups.trailing_zeros() as usize;
            let end = start + (groups >> start).trailing_ones() as usize;
            score += self.run(blocks, 2, start, end);
            groups &= !((1 << end) - 1);
        }
        for (&id, s) in self.local.iter().zip(p.shifts[..days].windows(3)) {
            let table = &blocks[id as usize];
            score += table[s[0] as usize + 5 * s[1] as usize + 25 * s[2] as usize] as i32;
        }
        score
    }
}

struct Roster {
    days: usize,
    kinds: usize,
    columns: Vec<u32>,
    plans: Vec<Plan>,
    prices: Vec<Prices>,
    blocks: Vec<Block>,
}

impl Roster {
    fn search(&mut self, expected: f64, stop: &impl Fn() -> bool) -> Option<Vec<Plan>> {
        let n = self.plans.len();
        let mut scores: Vec<_> = self
            .prices
            .iter()
            .zip(&self.plans)
            .map(|(c, p)| c.score(&self.blocks, self.days, p))
            .collect();
        // At most 128 workers, each with <= 31 daily runs, 8 group
        // runs, 29 local windows and a count term, all priced in u16.
        let mut total: i32 = scores.iter().sum();
        if total as f64 != expected || total == 0 {
            return None;
        }
        let mut best = total;
        let mut saved = self.plans.clone();
        let mut seed = 123456789u32;
        let mut draw = |range: usize| {
            seed ^= seed << 13;
            seed ^= seed >> 17;
            seed ^= seed << 5;
            ((seed as u64 * range as u64) >> 32) as usize
        };
        // Scale work down for small rosters. A proposal only touches two
        // workers and their cached totals. Keep the best across uphill moves.
        let batch = self.columns.len().min(2048);
        for epoch in 0..1000 {
            if stop() || best == 0 {
                break;
            }
            let temperature = 4. * 0.04f64.powf(epoch as f64 / 1000.);
            // Integer Metropolis thresholds. Above 67 units the probability
            // at the hottest epoch is less than one draw in 2^24.
            let mut accept = [0u32; 68];
            for (delta, threshold) in accept.iter_mut().enumerate().skip(1) {
                *threshold = ((-(delta as f64) / temperature).exp() * 16777216.).ceil() as u32;
                if *threshold <= 1 {
                    break;
                }
            }
            for _ in 0..batch {
                let i = draw(n);
                let j = draw(n);
                if i == j {
                    continue;
                }
                let start = draw(self.days);
                let len = match draw(4) {
                    0 => 1,
                    1 => 2,
                    2 => 1 + draw(7),
                    _ => 1 + draw(self.days),
                };
                let end = (start + len).min(self.days);
                let (mut a, mut b) = (self.plans[i], self.plans[j]);
                if a.shifts[start..end] == b.shifts[start..end] {
                    continue;
                }
                a.shifts[start..end].swap_with_slice(&mut b.shifts[start..end]);
                let change = (a.work ^ b.work) & ((1 << end) - (1 << start));
                a.work ^= change;
                b.work ^= change;
                let sa = self.prices[i].score(&self.blocks, self.days, &a);
                let sb = self.prices[j].score(&self.blocks, self.days, &b);
                let delta = sa + sb - scores[i] - scores[j];
                if delta > 0
                    && draw(1 << 24) as u32 >= accept.get(delta as usize).copied().unwrap_or(0)
                {
                    continue;
                }
                self.plans[i] = a;
                self.plans[j] = b;
                scores[i] = sa;
                scores[j] = sb;
                total += delta;
                if total < best {
                    best = total;
                    saved.copy_from_slice(&self.plans);
                }
            }
        }
        ((best as f64) < expected).then_some(saved)
    }
}

pub(super) fn improve(
    p: &Problem,
    point: &Incumbent,
    stop: impl Fn() -> bool,
) -> Option<Vec<(u32, bool)>> {
    let mut roster = compile::compile(p, &point.x, &stop)?;
    // Avoid cancellation when the model has a large objective offset.
    let expected = p.objective().iter().zip(&point.x).map(|(c, x)| c * x).sum();
    let plans = roster.search(expected, &stop)?;
    let mut fixed = Vec::with_capacity(roster.columns.len());
    for (plan, cols) in plans
        .iter()
        .zip(roster.columns.chunks_exact(roster.kinds * roster.days))
    {
        for (t, &j) in cols.iter().enumerate() {
            fixed.push((
                j,
                plan.shifts[t / roster.kinds] as usize == t % roster.kinds + 1,
            ));
        }
    }
    Some(fixed)
}
