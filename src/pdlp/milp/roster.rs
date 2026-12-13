//! Exchange intervals between two workers without changing any cover sum.
//! Read-only prices are shared across trials. Each trial owns its plans.

use super::{Incumbent, Problem};
mod compile;

const WIDTH: usize = 32;
#[derive(Default, Clone, Copy)]
struct Plan {
    work: u32,
    shifts: [u8; WIDTH],
}

struct Cost {
    local: Vec<[u16; 125]>,
    runs: Vec<u16>,
    count: [u16; WIDTH],
    groups: Vec<u32>,
}

impl Cost {
    fn new(days: usize) -> Self {
        Self {
            local: vec![[0; 125]; days - 2],
            runs: vec![0; 3 * WIDTH * WIDTH],
            count: [0; WIDTH],
            groups: vec![],
        }
    }

    fn score(&self, p: Plan) -> i32 {
        let mut score = self.count[p.work.count_ones() as usize] as i32;
        let days = self.local.len() + 2;
        let mut edges = ((p.work ^ (p.work << 1)) & !1) | (1 << days);
        let mut start = 0;
        while edges != 0 {
            let end = edges.trailing_zeros() as usize;
            let rest = usize::from(p.work & (1 << start) == 0);
            score += self.runs[rest * WIDTH * WIDTH + start * WIDTH + end] as i32;
            start = end;
            edges &= edges - 1;
        }
        let mut groups = self.groups.iter().enumerate().fold(0u32, |m, (g, &mask)| {
            m | (u32::from(mask & p.work != 0) << g)
        });
        while groups != 0 {
            let start = groups.trailing_zeros() as usize;
            let end = start + (groups >> start).trailing_ones() as usize;
            score += self.runs[2 * WIDTH * WIDTH + start * WIDTH + end] as i32;
            groups &= !((1 << end) - 1);
        }
        for (table, s) in self.local.iter().zip(p.shifts.windows(3)) {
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
    costs: Vec<Cost>,
}

impl Roster {
    fn search(&mut self, expected: f64, stop: &impl Fn() -> bool) -> Option<Vec<Plan>> {
        let n = self.plans.len();
        let mut scores: Vec<_> = self
            .costs
            .iter()
            .zip(&self.plans)
            .map(|(c, &p)| c.score(p))
            .collect();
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
                let sa = self.costs[i].score(a);
                let sb = self.costs[j].score(b);
                let delta = sa + sb - scores[i] - scores[j];
                if delta > 0
                    && draw(1 << 24) as f64 >= (-f64::from(delta) / temperature).exp() * 16777216.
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
    let plans = roster.search(point.objective - p.offset(), &stop)?;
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
