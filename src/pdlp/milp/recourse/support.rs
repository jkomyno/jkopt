//! Enumerate each paid support once, anchored at its cheapest marginal
//! route. Moving flow from the anchor can only increase the linear cost.

use super::{GROUPS, Model, Prices, SPLITS};

#[derive(Clone, Copy, Default)]
pub(super) struct Split {
    pub group: usize,
    pub route: usize,
}

#[derive(Clone, Copy, Default)]
pub(super) struct Plan {
    pub anchor: [usize; GROUPS],
    pub shifts: [Split; SPLITS],
    pub len: usize,
    pub excess: i64,
}

impl Plan {
    pub fn join(mut self, tail: &Self, start: usize) -> Option<Self> {
        self.anchor[start..].copy_from_slice(&tail.anchor[start..]);
        let end = self.len + tail.len;
        self.shifts
            .get_mut(self.len..end)?
            .copy_from_slice(&tail.shifts[..tail.len]);
        self.len = end;
        self.excess += tail.excess;
        Some(self)
    }
}

pub(super) struct Supports<'a> {
    pub model: &'a Model,
    pub prices: &'a Prices,
    pub end: usize,
    pub limit: i64,
    pub truncate: Option<usize>,
    pub min_fee: i64,
    pub stop: &'a dyn Fn() -> bool,
}

impl Supports<'_> {
    pub fn visit(&self, start: usize, f: &mut impl FnMut(&Plan) -> Option<()>) -> Option<()> {
        self.filtered(start, |_, _| false, f)
    }

    pub fn filtered(
        &self,
        start: usize,
        skip: impl Fn(&Plan, usize) -> bool,
        f: &mut impl FnMut(&Plan) -> Option<()>,
    ) -> Option<()> {
        self.walk(&mut Plan::default(), start, 0, &mut 0, &skip, f)
    }

    fn walk(
        &self,
        plan: &mut Plan,
        i: usize,
        first: usize,
        steps: &mut usize,
        skip: &impl Fn(&Plan, usize) -> bool,
        f: &mut impl FnMut(&Plan) -> Option<()>,
    ) -> Option<()> {
        *steps += 1;

        if *steps > 4_000_000 || ((*steps - 1) & 127 == 0 && (self.stop)()) {
            return None;
        }
        if i == self.end {
            return f(plan);
        }
        if first > 0 {
            self.walk(plan, i + 1, 0, steps, skip, f)?;

            if self.truncate == Some(plan.len) || plan.excess + self.min_fee >= self.limit {
                return Some(());
            }
        } else if skip(plan, i) {
            return Some(());
        }

        let choices = &self.model.demands[i].routes;

        for (u, &j) in choices.iter().enumerate().skip(first) {
            let cost = if first == 0 {
                self.prices.excess[j]
            } else {
                self.prices.fee[j]
            };

            if plan.excess + cost >= self.limit {
                continue;
            }

            if first == 0 {
                plan.anchor[i] = j;
            } else {
                let excluded = &self.model.conflicts[self.model.gate[j]];
                let conflicts = |l| excluded.contains(&self.model.gate[l]);

                if conflicts(plan.anchor[i])
                    || plan.shifts[..plan.len]
                        .iter()
                        .any(|s| s.group == i && conflicts(s.route))
                {
                    continue;
                }

                *plan.shifts.get_mut(plan.len)? = Split { group: i, route: j };
                plan.len += 1;
            }

            plan.excess += cost;
            self.walk(plan, i, u + 1, steps, skip, f)?;
            plan.excess -= cost;
            plan.len -= usize::from(first != 0);
        }
        Some(())
    }
}
