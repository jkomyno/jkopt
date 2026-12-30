//! After pricing each group independently, list only schedules
//! whose optimistic cost is below the outstanding global cutoff.
//! Each price vector supplies another additive test at every depth.

use super::{Budget, CLIENTS, Class, Plan, Prices, Trucks, UNIT, assign::Assignment};

const TESTS: usize = 64;
type Bills = [i64; TESTS];
struct OptionCost {
    plan: Plan,
    loss: Bills,
}

#[derive(Default)]
struct Line {
    customer: usize,
    choices: Vec<OptionCost>,
}
#[derive(Default, Clone, Copy)]
pub(super) struct Candidate {
    pub(super) price: i64,
    pub(super) used: u16,
    pub(super) assignment: Assignment,
}

#[derive(Default)]
pub(super) struct Screen {
    prices: Vec<Prices>,
    lines: [Line; CLIENTS],
}

impl Screen {
    fn scenarios(&mut self, model: &Class, data: &Trucks, allow: u16, base: Prices) {
        self.prices.clear();
        self.prices.push(base);
        for (j, &stock) in base.stock.iter().enumerate() {
            if stock > 0 {
                for factor in [6, 7, 9, 10] {
                    let mut p = base;
                    p.stock[j] = stock * factor / 8;
                    self.prices.push(p);
                }
            }
        }
        for t in 0..data.days {
            if allow & (1 << t) == 0 {
                continue;
            }
            let rate = model.customers.iter().map(|c| c.fee[0][t]).min().unwrap() * UNIT
                / data.small[t].max(1);
            let stock = base.truck[t];
            for v in [
                0,
                stock / 2,
                stock + rate / 4,
                stock + rate * 3 / 4,
                stock + rate * 2,
            ] {
                let mut p = base;
                p.truck[t] = v;
                self.prices.push(p);
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn list(
        &mut self,
        data: &Trucks,
        side: usize,
        allow: u16,
        price: Prices,
        cutoff: i64,
        answers: &mut Vec<Candidate>,
        budget: &mut Budget<'_>,
    ) -> Option<()> {
        let model = &data.classes[side];
        answers.clear();
        let slack = cutoff - price.bound;
        if slack <= 0 {
            return Some(());
        }
        self.scenarios(model, data, allow, price);
        let k = self.prices.len();
        let mut start = [0; TESTS];
        // Count each pass over the retained plans at a new tariff.
        for _ in 0..k {
            if !budget.step() {
                return None;
            }
        }
        for (b, &p) in start.iter_mut().zip(&self.prices) {
            *b = model.base * UNIT - p.rebate(model, data, allow);
        }
        let n = model.customers.len();
        let lines = &mut self.lines[..n];
        for (i, (c, line)) in model.customers.iter().zip(lines.iter_mut()).enumerate() {
            if (budget.stop)() {
                return None;
            }
            let mut max = 0;
            line.customer = i;
            line.choices.clear();
            c.profiles(data.days, allow, price, |_, gain| {
                max = max.max(gain);
            });
            // A plan losing the entire remaining margin even with the
            // other groups chosen independently can be removed before
            // testing alternate tariffs. Recompute the best remaining
            // plan at every tariff, including unfavorable negative gains.
            let mut top = [i64::MIN; TESTS];
            c.profiles(data.days, allow, price, |plan, gain| {
                if max - gain >= slack || line.choices.len() > 1024 {
                    return;
                }
                let mut loss = [0; TESTS];
                for (j, &p) in self.prices.iter().enumerate() {
                    loss[j] = if j == 0 {
                        gain
                    } else {
                        c.evaluate(data.days, plan, p)
                    };
                    top[j] = top[j].max(loss[j]);
                }
                line.choices.push(OptionCost { plan, loss });
            });
            if line.choices.len() > 1024 {
                return None;
            }
            for (bound, v) in start.iter_mut().zip(top).take(k) {
                *bound -= v;
            }
            for cost in &mut line.choices {
                for (v, max) in cost.loss.iter_mut().zip(top).take(k) {
                    *v = max - *v;
                }
            }
        }
        for line in &mut *lines {
            line.choices
                .retain(|c| (0..k).all(|j| c.loss[j] + start[j] < cutoff));
            line.choices.sort_unstable_by_key(|c| c.loss[0]);
            if line.choices.is_empty() {
                return Some(());
            }
        }
        lines.sort_unstable_by_key(|l| l.choices.len());
        let mut walk = Walk {
            answers,
            cutoff,
            k,
            visits: 0,
            allocation: Assignment::default(),
            stop: budget.stop,
        };
        walk.visit(lines, &start, 0)?;
        answers.sort_unstable_by_key(|s| s.price);
        Some(())
    }
}
struct Walk<'a> {
    answers: &'a mut Vec<Candidate>,
    cutoff: i64,
    k: usize,
    visits: usize,
    stop: &'a dyn Fn() -> bool,
    allocation: Assignment,
}
impl Walk<'_> {
    fn visit(&mut self, lines: &[Line], cost: &Bills, used: u16) -> Option<()> {
        let Some((line, other)) = lines.split_first() else {
            self.answers.push(Candidate {
                price: *cost[..self.k].iter().max()?,
                used,
                assignment: self.allocation,
            });
            return (self.answers.len() <= 50000).then_some(());
        };
        let mut next = [0; TESTS];
        'p: for p in &line.choices {
            self.visits += 1;
            if self.visits > 4_000_000 || (self.visits.is_multiple_of(1024) && (self.stop)()) {
                return None;
            }
            if p.loss[0] + cost[0] >= self.cutoff {
                break;
            }
            for ((out, c), delta) in next.iter_mut().zip(cost).zip(&p.loss).take(self.k) {
                let v = c + delta;
                if v >= self.cutoff {
                    continue 'p;
                }
                *out = v;
            }
            self.allocation.stops[line.customer] = p.plan;
            self.visit(other, &next, used | p.plan.full)?;
        }
        Some(())
    }
}
