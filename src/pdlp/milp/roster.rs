//! Exchange intervals between two workers without changing any cover sum.
//! Read-only prices are shared across trials. Each trial owns its plans.

use super::super::simplex::Simplex;
use super::{Incumbent, Problem};

mod compile;

const WIDTH: usize = 32;
const EPOCHS: usize = 1500;
const BATCH_LIMIT: usize = 2048;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Score {
    calendar: i32,
    total: i32,
}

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

    fn calendar(&self, blocks: &[Block], days: usize, work: u32) -> i32 {
        let mut score = self.count[work.count_ones() as usize] as i32;
        let mut edges = ((work ^ (work << 1)) & !1) | (1 << days);
        let mut start = 0;

        while edges != 0 {
            let end = edges.trailing_zeros() as usize;
            let rest = usize::from(work & (1 << start) == 0);
            score += self.run(blocks, rest, start, end);
            start = end;
            edges &= edges - 1;
        }

        if self.groups == [0; 8] {
            return score;
        }

        let mut groups = self
            .groups
            .iter()
            .enumerate()
            .fold(0u32, |m, (g, &mask)| m | (u32::from(mask & work != 0) << g));

        while groups != 0 {
            let start = groups.trailing_zeros() as usize;
            let end = start + (groups >> start).trailing_ones() as usize;
            score += self.run(blocks, 2, start, end);
            groups &= !((1 << end) - 1);
        }
        score
    }

    // Price every complete three-day window in [start, end).
    fn local_cost(&self, blocks: &[Block], plan: &Plan, start: usize, end: usize) -> i32 {
        let mut score = 0;

        for (&id, s) in self.local[start..]
            .iter()
            .zip(plan.shifts[start..end].windows(3))
        {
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

// Integer Metropolis thresholds. Above 67 units the probability
// at the hottest epoch is less than one draw in 2^24.
fn thresholds(epoch: usize) -> [u32; 68] {
    let temperature = 4. * 0.04f64.powf(epoch as f64 / EPOCHS as f64);
    let mut accept = [0u32; 68];

    for (delta, threshold) in accept.iter_mut().enumerate().skip(1) {
        *threshold = ((-(delta as f64) / temperature).exp() * 16777216.).ceil() as u32;

        if *threshold <= 1 {
            break;
        }
    }
    accept
}

impl Roster {
    fn score(&self, worker: usize) -> Score {
        let prices = &self.prices[worker];
        let plan = &self.plans[worker];
        let calendar = prices.calendar(&self.blocks, self.days, plan.work);
        Score {
            calendar,
            total: calendar + prices.local_cost(&self.blocks, plan, 0, self.days),
        }
    }

    fn rescore(&self, worker: usize, old: Score, plan: &Plan, start: usize, end: usize) -> Score {
        let prices = &self.prices[worker];
        let before = &self.plans[worker];
        let calendar = if before.work == plan.work {
            old.calendar
        } else {
            prices.calendar(&self.blocks, self.days, plan.work)
        };

        // Only windows overlapping the exchange can change.
        let window = |p: &Plan| {
            prices.local_cost(
                &self.blocks,
                p,
                start.saturating_sub(2),
                (end + 2).min(self.days),
            )
        };

        Score {
            calendar,
            total: old.total - old.calendar + calendar + window(plan) - window(before),
        }
    }

    fn assign(&mut self, p: &Problem, masks: &[u32]) {
        for (plan, &mask) in self.plans.iter_mut().zip(masks) {
            *plan = Plan {
                work: mask,
                ..Plan::default()
            };
        }

        for d in 0..self.days {
            let mut slots = self
                .plans
                .iter_mut()
                .filter(|plan| plan.work & (1 << d) != 0);

            for k in 0..self.kinds {
                let count = p.row_bounds().lower()[d * self.kinds + k] as usize;

                for plan in slots.by_ref().take(count) {
                    plan.shifts[d] = (k + 1) as u8;
                }
            }
        }
    }

    fn search(
        &mut self,
        expected: f64,
        target: i32,
        fixed_days: bool,
        stop: &impl Fn() -> bool,
    ) -> Option<Vec<Plan>> {
        let (best, saved) = if fixed_days {
            self.cool(target, true, 10, 1, stop)
        } else {
            let initial: i32 = (0..self.plans.len()).map(|w| self.score(w).total).sum();

            if initial as f64 != expected || initial <= target {
                return None;
            }
            if target > 0 && self.columns.len() <= BATCH_LIMIT {
                // Two independent cooling schedules from the same seed.
                // Together they use 2 * 500 + 375 of the 1,500 batches.
                let seed = self.plans.clone();
                let first = self.cool(target, false, 3, 2, stop);

                if first.0 <= target || stop() {
                    first
                } else {
                    self.plans = seed;
                    let second = self.cool(target, false, 4, 1, stop);

                    if second.0 < first.0 { second } else { first }
                }
            } else {
                // A capped batch samples fewer moves than shift columns.
                // Use the whole budget for a single slow cooling cycle.
                self.cool(target, false, 1, 1, stop)
            }
        };
        ((best as f64) < expected).then_some(saved)
    }

    fn cool(
        &mut self,
        target: i32,
        fixed_days: bool,
        stride: usize,
        cycles: usize,
        stop: &impl Fn() -> bool,
    ) -> (i32, Vec<Plan>) {
        let n = self.plans.len();
        let mut scores: Vec<_> = (0..n).map(|k| self.score(k)).collect();
        // At most 128 workers, each with <= 31 daily runs, 8 group
        // runs, 29 local windows and a count term, all priced in u16.
        let mut total: i32 = scores.iter().map(|s| s.total).sum();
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
        let batch = self.columns.len().min(BATCH_LIMIT);
        let batches = EPOCHS / stride * cycles;
        let challengers = if fixed_days { 0 } else { 3 };

        for step in 0..batches {
            if stop() || best <= target {
                break;
            }

            let epoch = step * stride % EPOCHS;

            if epoch == 0 && step != 0 {
                self.plans.copy_from_slice(&saved);

                for (w, score) in scores.iter_mut().enumerate() {
                    *score = self.score(w);
                }

                total = best;
            }

            let accept = thresholds(epoch);

            for _ in 0..batch {
                // A four-way tournament targets expensive assignments.
                // The other worker remains uniform, even at zero cost.
                let mut i = draw(n);

                for _ in 0..challengers {
                    let k = draw(n);

                    if scores[k].total > scores[i].total {
                        i = k;
                    }
                }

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
                let change = (a.work ^ b.work) & ((1 << end) - (1 << start));

                if fixed_days && change != 0 {
                    continue;
                }

                a.shifts[start..end].swap_with_slice(&mut b.shifts[start..end]);
                a.work ^= change;
                b.work ^= change;
                let sa = self.rescore(i, scores[i], &a, start, end);
                let sb = self.rescore(j, scores[j], &b, start, end);
                let delta = sa.total + sb.total - scores[i].total - scores[j].total;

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

        (best, saved)
    }
}

pub(super) struct Trial {
    pub fixed: Option<Vec<(u32, bool)>>,
    pub lower: Option<f64>,
}

pub(super) fn improve(
    p: &Problem,
    simplex: &Simplex,
    point: &Incumbent,
    stop: impl Fn() -> bool,
    exchange_stop: impl Fn() -> bool,
) -> Option<Trial> {
    let (mut roster, dual) = compile::compile(p, simplex, &point.x, &stop)?;
    // Avoid cancellation when the model has a large objective offset.
    let expected = p.objective().iter().zip(&point.x).map(|(c, x)| c * x).sum();

    let (lower, masks) = dual.map_or((None, None), |dp| {
        let (b, m) = dp.lower(&stop);
        (Some(b), m)
    });
    if let Some(m) = &masks {
        roster.assign(p, m);
    }
    let plans = roster.search(
        expected,
        lower.unwrap_or(0.) as i32,
        masks.is_some(),
        &exchange_stop,
    );

    let fixed = plans.map(|plans| {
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
        fixed
    });

    Some(Trial { fixed, lower })
}
