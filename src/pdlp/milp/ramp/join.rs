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
    scratch: Vec<Pattern>,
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
            self.scratch.clear();

            for x in arm.iter() {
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

                    if self.scratch.len() >= MAX_LIST {
                        return None;
                    }
                    self.scratch.push(Pattern {
                        selected: x.selected | y.selected,
                        produced,
                        paid,
                    });
                }
            }
            std::mem::swap(arm, &mut self.scratch);
        }
        Some(())
    }

    fn lookup(&mut self, w: &Window, out: &mut Plans, work: &mut Work<'_>) -> Option<()> {
        let [a, b] = &mut self.arms;
        b.sort_unstable_by(|x, y| x.produced.lo.total_cmp(&y.produced.lo));
        // Search by the lower endpoint. Widen the lookup by the largest
        // rounding interval so a tie at the minimum cannot be missed.
        let pad = b
            .iter()
            .map(|x| sum(x.produced.hi, -x.produced.lo).1)
            .fold(0., f64::max);

        for x in a {
            work.spend(1)?;

            let first = sum(sum(w.min, -x.produced.hi).0, -pad).0;
            let pos = b.partition_point(|t| t.produced.lo < first);

            for y in &b[pos..] {
                work.spend(1)?;

                let z = x.produced.add(y.produced);

                if z.lo > w.max {
                    break;
                }

                if z.hi < w.min {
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
