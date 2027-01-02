//! Join independent packing components inside a priced production interval.

use super::{
    Model, Problem, Work,
    price::{FREE, Prices, Range, Window},
    rounding::{product, sum},
};

fn pop(x: &mut u128) -> usize {
    let j = x.trailing_zeros() as usize;
    *x &= *x - 1;
    j
}

#[derive(Default, Clone, Copy, Debug)]
struct Pattern {
    selected: u128,
    produced: Range,
    paid: f64,
    next: u16,
}

#[derive(Default)]
pub(super) struct Plans {
    pub choices: Vec<usize>,
    pub forced: Vec<usize>,
    pub defaults: Vec<(usize, u128)>,
    pub list: Vec<(u128, Range, f64)>,
}

pub(super) struct Input<'a> {
    pub p: &'a Problem,
    pub m: &'a Model,
    pub step: usize,
    pub prices: &'a Prices,
    pub window: Window,
}

struct Choice {
    hit: u128,
    amt: f64,
    cost: f64,
}

#[derive(Default)]
pub(super) struct Join {
    pos: Vec<u8>,
    columns: Vec<Choice>,
    fees: Vec<(u128, f64)>,
    parts: Vec<(usize, usize)>,
    patterns: Vec<Pattern>,
    arms: [Vec<Pattern>; 2],
}

const MAX_LIST: usize = 32_768;
const RESIDUAL: u8 = u8::MAX - 1;

impl Join {
    fn expand(
        &mut self,
        w: &Window,
        mut bits: u128,
        component: u128,
        combo: Pattern,
        work: &mut Work<'_>,
    ) -> Option<()> {
        work.spend(self.fees.len() + 1)?;

        if combo.produced.lo > w.max || combo.paid > w.left {
            return Some(());
        }
        let mut offer = combo;

        for &(test, charge) in &self.fees {
            if test & component != 0 && test & combo.selected == 0 {
                offer.paid = sum(offer.paid, charge).0;
            }
        }
        if offer.paid <= w.left {
            if self.patterns.len() >= MAX_LIST {
                return None;
            }
            self.patterns.push(offer);
        }
        while bits != 0 {
            let j = pop(&mut bits);
            let item = &self.columns[j];
            let next = Pattern {
                selected: combo.selected | (1 << j),
                produced: combo.produced.plus(item.amt),
                paid: sum(combo.paid, item.cost).0,
                next: u16::MAX,
            };
            self.expand(w, bits & !item.hit, component, next, work)?;
        }
        Some(())
    }

    fn combine(
        &mut self,
        w: &Window,
        available: u128,
        initial: Pattern,
        work: &mut Work<'_>,
    ) -> Option<()> {
        self.patterns.clear();
        self.parts.clear();

        // No packing constraint crosses two components. Enumerate each once,
        // then balance the two products by their current number of choices.
        let mut left = available;

        while left != 0 {
            let mut active = 1_u128 << left.trailing_zeros();
            let mut part = active;

            while active != 0 {
                let next = self.columns[pop(&mut active)].hit & !part;
                active |= next;
                part |= next;
            }
            left &= !part;
            let begin = self.patterns.len();
            self.expand(w, part, part, Pattern::default(), work)?;
            self.parts.push((begin, self.patterns.len() - begin));
        }

        self.parts
            .sort_unstable_by_key(|&(_, n)| std::cmp::Reverse(n));
        self.arms[0].clear();
        self.arms[1].clear();
        self.arms[0].push(initial);
        self.arms[1].push(Pattern::default());

        for &(begin, count) in &self.parts {
            let k = usize::from(self.arms[0].len() > self.arms[1].len());
            let arm = &mut self.arms[k];

            // Consume the old entries from the back. A swap can
            // only move a finished product, leaving the unexpanded
            // prefix intact. Both halves reuse their own storage.
            for k in (0..arm.len()).rev() {
                let x = arm.swap_remove(k);
                work.spend(count + 1)?;

                for y in &self.patterns[begin..begin + count] {
                    let paid = sum(x.paid, y.paid).0;

                    if paid > w.left {
                        continue;
                    }

                    let produced = x.produced.add(y.produced);

                    if produced.lo > w.max {
                        continue;
                    }

                    if arm.len() >= MAX_LIST {
                        return None;
                    }
                    arm.push(Pattern {
                        selected: x.selected | y.selected,
                        produced,
                        paid,
                        next: u16::MAX,
                    });
                }
            }
        }
        Some(())
    }

    fn lookup(&mut self, w: &Window, out: &mut Plans, work: &mut Work<'_>) -> Option<()> {
        let [a, b] = &mut self.arms;

        if a.is_empty() || b.is_empty() || w.min > w.max {
            return Some(());
        }
        const BINS: usize = 2048;
        let mut heads = [u16::MAX; BINS];
        let size = b.len().min(BINS);
        let mut start = f64::INFINITY;
        let mut stop = 0_f64;
        let mut pad = 0_f64;

        for y in b.iter() {
            let r = y.produced;
            start = start.min(r.lo);
            stop = stop.max(r.lo);
            pad = pad.max(sum(r.hi, -r.lo).1);
        }

        // A monotone map puts every possible partner between the
        // buckets of the widened endpoints, even for equal outputs.
        // Bucket collisions only add checks. The final comparison
        // still uses the directed sum of both output ranges.
        let rate = size as f64 / (stop - start);
        let rate = if rate.is_finite() { rate } else { 0. };
        let bucket = |v: f64| (((v - start) * rate) as usize).min(size - 1);

        for (i, y) in b.iter_mut().enumerate() {
            let bin = &mut heads[bucket(y.produced.lo)];
            y.next = *bin;
            *bin = i as u16;
        }
        for x in a {
            let first = sum(sum(w.min, -x.produced.hi).0, -pad).0;
            let last = sum(w.max, -x.produced.lo).1;

            if last < start || first > stop {
                continue;
            }
            let (lo, hi) = (bucket(first), bucket(last));
            work.spend(hi - lo + 1)?;

            for &head in &heads[lo..=hi] {
                let mut next = head;

                while next != u16::MAX {
                    work.spend(1)?;

                    let y = &b[usize::from(next)];
                    next = y.next;
                    let z = x.produced.add(y.produced);

                    if z.lo > w.max || z.hi < w.min {
                        continue;
                    }
                    let short = sum(w.goal, -z.hi).0.max(0.);
                    let paid = sum(sum(x.paid, y.paid).0, product(w.rate, short).0).0;

                    if paid <= w.left {
                        if out.list.len() >= MAX_LIST {
                            return None;
                        }
                        out.list.push((x.selected | y.selected, z, paid));
                    }
                }
            }
        }

        out.list.sort_unstable_by(|a, b| a.2.total_cmp(&b.2));
        Some(())
    }

    pub fn choices(
        &mut self,
        input: Input<'_>,
        out: &mut Plans,
        work: &mut Work<'_>,
    ) -> Option<()> {
        let Input {
            p,
            m,
            step,
            prices: df,
            window: w,
        } = input;

        out.list.clear();
        out.choices.clear();
        out.forced.clear();
        self.columns.clear();
        self.fees.clear();
        self.pos.clear();
        self.pos.resize(p.num_vars(), u8::MAX);

        let mut base = Pattern::default();

        out.defaults.clear();

        if step + 1 == m.stages.len() {
            for (g, &fee) in m.packs.iter().zip(&df.fees) {
                if let Some(j) = g.residual
                    && df.states[j] == FREE
                    && fee > w.left
                {
                    self.pos[j] = RESIDUAL;
                }
            }
        }
        for &j in &m.stages[step].choices {
            match df.states[j] {
                FREE if self.pos[j] == RESIDUAL => {}
                FREE => {
                    let n = out.choices.len();

                    if n >= 128 {
                        return None;
                    }

                    out.choices.push(j);
                    self.pos[j] = n as u8;
                    self.columns.push(Choice {
                        hit: 1 << n,
                        amt: m.targets[j],
                        cost: df.cost[j].max(0.),
                    });
                }
                1 => {
                    out.forced.push(j);
                    base.produced = base.produced.plus(m.targets[j]);
                }
                _ => {}
            }
        }
        for (g, &fee) in m.packs.iter().zip(&df.fees) {
            let mut set = 0_u128;
            // Leaving this row open now costs at least the cheaper of
            // an empty packing and a share of a future choice. This
            // bound only orders and filters this list. The next period
            // will recompute it after committing the actual decisions.
            let mut fee = fee;

            for &j in p.constraints().row(g.row).0 {
                let j = j as usize;

                if self.pos[j] == RESIDUAL {
                    continue;
                }
                if self.pos[j] != u8::MAX {
                    set |= 1_u128 << self.pos[j];
                } else if df.states[j] == 1 {
                    fee = 0.;
                } else if df.states[j] == FREE {
                    fee = fee.min(df.deferred[j]);
                }
            }
            let mut bits = set;

            while bits != 0 {
                self.columns[pop(&mut bits)].hit |= set;
            }
            // If omitting the row would cost too much, pay for its
            // private alternative exactly when the other bits are clear.
            let fee = if let Some(j) = g.residual
                && self.pos[j] == RESIDUAL
            {
                out.defaults.push((j, set));
                df.cost[j].max(0.)
            } else {
                fee
            };

            if fee > 0. {
                if set != 0 {
                    self.fees.push((set, fee));
                } else {
                    base.paid = sum(base.paid, fee).0;
                }
            }
        }
        if base.paid > w.left || base.produced.lo > w.max {
            return Some(());
        }

        let n = self.columns.len();
        let avail = if n == 128 {
            u128::MAX
        } else {
            (1_u128 << n) - 1
        };
        self.combine(&w, avail, base, work)?;
        self.lookup(&w, out, work)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bucket_collisions_and_one_bit_intervals_retain_all_possible_partners() {
        let mut join = Join::default();
        let mut plans = Plans::default();
        let mut work = Work {
            left: 1 << 24,
            stop: &|| false,
        };

        for amount in [0., f64::from_bits(1), 1e-309, 0.5, 127.5, 1e50] {
            join.arms[0].clear();
            join.arms[1].clear();
            join.arms[0].push(Pattern::default());

            for i in 0..4096 {
                let target = match i % 5 {
                    0 => amount,
                    1 => amount.next_up(),
                    2 => amount.next_down().max(0.),
                    3 => amount * 1.5,
                    _ => amount * 0.25,
                };
                join.arms[1].push(Pattern {
                    selected: i,
                    produced: Range {
                        lo: target,
                        hi: target.next_up(),
                    },
                    ..Pattern::default()
                });
            }

            plans.list.clear();

            let window = Window {
                min: amount,
                max: amount,
                goal: amount,
                rate: 0.,
                left: 0.,
            };
            join.lookup(&window, &mut plans, &mut work).unwrap();
            let mut found: Vec<_> = plans.list.iter().map(|plan| plan.0).collect();
            found.sort_unstable();
            let expected: Vec<_> = join.arms[1]
                .iter()
                .filter(|t| t.produced.lo <= amount && t.produced.hi >= amount)
                .map(|t| t.selected)
                .collect();
            assert_eq!(found, expected);
        }
    }
}
