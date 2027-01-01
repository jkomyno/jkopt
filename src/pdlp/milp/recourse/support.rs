//! Enumerate each paid support once, anchored at its cheapest marginal
//! route. Moving flow from the anchor can only increase the linear cost.

use super::{GROUPS, Model, Prices, SPLITS};

// The reader admits at most 512 gated routes and GROUPS demands.
#[derive(Clone, Copy, Default)]
pub(super) struct Split {
    pub(super) group: u16,
    pub(super) route: u16,
}

#[derive(Clone, Copy, Default)]
pub(super) struct Plan {
    pub(super) anchor: [u16; GROUPS],
    pub shifts: [Split; SPLITS],
    pub len: usize,
    pub excess: i64,
}

impl Split {
    pub fn group(self) -> usize {
        self.group as usize
    }

    pub fn route(self) -> usize {
        self.route as usize
    }
}

impl Plan {
    pub fn anchor(&self, d: usize) -> usize {
        self.anchor[d] as usize
    }

    pub fn anchors(&self, first: usize) -> impl Iterator<Item = usize> + '_ {
        self.anchor[first..].iter().map(|&x| x as usize)
    }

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
        self.filtered(start, |plan, end| {
            if end == self.end {
                f(plan)?;
            }
            Some(0)
        })
    }

    // Visit each completed prefix exactly once. Its lower bound on
    // extra tariffs remains valid while choosing routes for the next
    // demand. At the leaf the caller can evaluate the full assignment.
    pub fn filtered(
        &self,
        start: usize,
        mut visit: impl FnMut(&Plan, usize) -> Option<i64>,
    ) -> Option<()> {
        self.walk(
            &mut Plan::default(),
            start,
            0,
            self.limit,
            &mut 0,
            &mut visit,
        )
    }

    // The chosen routes must cover the entire demand even if each
    // could independently claim all the spare capacity.
    fn enough(&self, plan: &Plan, i: usize) -> bool {
        let need = self.model.demands[i].amount * super::boxes::SCALE;
        let cap = self.prices.volume[plan.anchor(i)];
        cap >= need
            || cap
                + plan.shifts[..plan.len]
                    .iter()
                    .rev()
                    .take_while(|s| s.group() == i)
                    .map(|s| self.prices.volume[s.route()])
                    .sum::<i64>()
                >= need
    }

    fn walk(
        &self,
        plan: &mut Plan,
        i: usize,
        first: usize,
        mut limit: i64,
        steps: &mut usize,
        visit: &mut impl FnMut(&Plan, usize) -> Option<i64>,
    ) -> Option<()> {
        *steps += 1;

        if *steps > 4_000_000 || ((*steps - 1) & 127 == 0 && (self.stop)()) {
            return None;
        }
        if first == 0 {
            let surcharge = visit(plan, i)?;
            limit = self.limit - surcharge;

            if i == self.end || plan.excess >= limit {
                return Some(());
            }
        } else {
            if self.enough(plan, i) {
                self.walk(plan, i + 1, 0, self.limit, steps, visit)?;
            }
            if self.truncate == Some(plan.len) || plan.excess + self.min_fee >= limit {
                return Some(());
            }
        }

        let choices = &self.model.demands[i].routes;

        for (u, &j) in choices.iter().enumerate().skip(first) {
            let cost = if first == 0 {
                self.prices.excess[j]
            } else {
                self.prices.fee[j]
            };

            if plan.excess + cost >= limit {
                continue;
            }

            if first == 0 {
                plan.anchor[i] = j as u16;
            } else {
                if let Some(excluded) = self.model.conflicts.get(j) {
                    let conflicts = |l: usize| excluded.contains(&(l as u16));

                    if conflicts(plan.anchor(i))
                        || plan.shifts[..plan.len]
                            .iter()
                            .any(|s| s.group() == i && conflicts(s.route()))
                    {
                        continue;
                    }
                }

                *plan.shifts.get_mut(plan.len)? = Split {
                    group: i as u16,
                    route: j as u16,
                };

                plan.len += 1;
            }

            plan.excess += cost;
            self.walk(plan, i, u + 1, limit, steps, visit)?;
            plan.excess -= cost;
            plan.len -= usize::from(first != 0);
        }
        Some(())
    }
}
