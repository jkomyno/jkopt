//! Use the same volume network to bound a schedule and to recover
//! shipments after selecting a particular vehicle at each stop.

use super::{
    Budget, CLIENTS, Class, Fleet, PERIODS, PRODUCTS, Plan, Trucks,
    dual::History,
    flow::{Flow, NONE},
};

const INF: i64 = i64::MAX / 4;

#[derive(Default, Clone, Copy, Debug)]
pub(super) struct Assignment {
    pub(super) stops: [Plan; CLIENTS],
    pub(super) second: [u16; PERIODS],
    pub(super) bill: i64,
}

pub(super) struct Trip<'a> {
    pub(super) trucks: &'a Trucks,
    pub(super) class: &'a Class,
    pub(super) reserved: u16,
    pub(super) plan: Assignment,
    pub(super) fixed: u16,
}

// The smaller class is solved before any regular vehicles are
// reserved. The same stops define the same flow under every mask
// that permits them. Cache only completed minima for this class.
pub(super) struct Unreserved<'a> {
    trucks: &'a Trucks,
    abundant: bool,
    recent: [Assignment; 24],
    saved: usize,
}

impl<'a> Unreserved<'a> {
    pub(super) fn new(trucks: &'a Trucks) -> Self {
        let g = &trucks.classes[1];
        Self {
            trucks,
            abundant: g.supply.iter().zip(g.demand).all(|(&x, y)| x >= y),
            recent: [Assignment::default(); 24],
            saved: 0,
        }
    }

    pub(super) fn fit(
        &mut self,
        plan: Assignment,
        flow: &mut Flow,
        history: &mut History,
        limit: i64,
        budget: &mut Budget<'_>,
    ) -> Option<Option<Assignment>> {
        let n = self.saved.min(self.recent.len());

        if let Some(&v) = self.recent[..n].iter().find(|p| p.stops == plan.stops) {
            return Some((v.bill < limit).then_some(v));
        }
        let mut trip = Trip {
            trucks: self.trucks,
            class: &self.trucks.classes[1],
            reserved: 0,
            plan,
            fixed: 0,
        };

        let answer = if self.abundant
            && let Some(fit) = trip.independent()
        {
            if !budget.step() {
                return None;
            }

            (fit.bill < limit).then_some(fit)
        } else {
            trip.fit(flow, history, limit, budget)?
        };
        if let Some(v) = answer {
            self.recent[self.saved % self.recent.len()] = v;
            self.saved += 1;
        }

        Some(answer)
    }
}

// The two trucks are interchangeable. Keep the first stop on
// the first truck. If at least two stops use just one truck, moving
// any of them to the empty truck also fits. For a single stop the
// empty part is the only choice.
pub(super) fn partitions(stops: u16) -> impl Iterator<Item = u16> {
    let free = stops & (stops - 1);
    std::iter::successors(Some(free), move |part| {
        let next = part.wrapping_sub(1) & free;
        (next != 0).then_some(next)
    })
}

type Owners = [[[u16; PERIODS]; PRODUCTS]; CLIENTS];

impl Trip<'_> {
    pub(super) fn base(&self) -> i64 {
        let mut price = self.class.base;

        for (c, &plan) in self.class.customers.iter().zip(&self.plan.stops) {
            for t in 0..self.trucks.days {
                if plan.visits(t) {
                    price += c.fee[usize::from(!plan.small(t))][t];
                }
            }
        }
        price * self.trucks.scale
    }

    // When the class has abundant stock, every order can take its
    // best available date independently. If those quantities also
    // fit one vehicle at each stop the relaxation is tight.
    fn independent(&self) -> Option<Assignment> {
        let data = self.trucks;
        let mut room = data.large;
        let mut small = data.capacity.map(|r| r[0]);
        let mut plan = self.plan;
        plan.bill = self.base();

        for (c, &stops) in self.class.customers.iter().zip(&plan.stops) {
            for item in c.products() {
                let mut best = 0;
                let mut at = 0;

                for t in (0..data.days).rev() {
                    if stops.visits(t) && item.saved[t] > best {
                        best = item.saved[t];
                        at = t;
                    }

                    if best > 0 {
                        let free = if stops.small(at) {
                            &mut small[at]
                        } else {
                            &mut room[at]
                        };
                        *free -= item.demand[t] * item.weight;

                        if *free < 0 {
                            return None;
                        }

                        plan.bill -= best * item.demand[t] * data.scale;
                    }
                }
            }
        }

        Some(plan)
    }

    fn run(
        &self,
        flow: &mut Flow,
        arcs: &mut Owners,
        history: Option<&mut History>,
        budget: &mut Budget<'_>,
    ) -> Option<i64> {
        flow.clear();

        let data = self.trucks;
        let s = self.class;
        let mut trip = [[0usize; 3]; PERIODS];

        for (t, row) in trip.iter_mut().enumerate().take(data.days) {
            let bit = 1 << t;
            row[0] = flow.node();
            flow.arc(row[0], 1, data.capacity[t][0], 0);
            let count = data.regular[t] - i64::from(self.reserved & bit != 0);
            row[1] = flow.node();

            if self.fixed & bit != 0 {
                row[2] = flow.node();
                flow.arc(row[1], 1, data.large[t], 0);
                flow.arc(row[2], 1, data.large[t], 0);
            } else {
                flow.arc(row[1], 1, data.large[t] * count, 0);
            }
        }
        for j in 0..PRODUCTS {
            if s.supply[j] > 0 {
                flow.arc(0, 2 + j, s.supply[j] * s.weight[j], 0);
            }
        }
        for (i, c) in s.customers.iter().enumerate() {
            let plan = self.plan.stops[i];

            for (j, p) in c.products().iter().enumerate() {
                let mut last = None;
                let mut demand = 0;

                for (t, row) in trip.iter().enumerate().take(data.days) {
                    demand += p.demand[t] * p.weight;

                    if !plan.visits(t) {
                        continue;
                    }

                    let node = flow.node();
                    let at = if plan.small(t) {
                        0
                    } else if self.fixed & (1 << t) != 0 && self.plan.second[t] & (1 << i) != 0 {
                        2
                    } else {
                        1
                    };

                    if demand > 0 {
                        flow.arc(2 + p.stock, node, demand, 0);
                        demand = 0;
                    }
                    if let Some(from) = last {
                        flow.arc(from, node, INF, 0);
                    }
                    arcs[i][j][t] =
                        flow.arc(node, row[at], INF, -p.saved[t] * (data.scale / p.weight));

                    last = Some(node);
                }
            }
        }
        let bill = flow.cost(self.base(), budget)?;

        if let Some(h) = history {
            h.record(flow, &trip[..data.days]);
        }

        Some(bill)
    }

    pub(super) fn fit(
        &mut self,
        flow: &mut Flow,
        history: &mut History,
        limit: i64,
        budget: &mut Budget<'_>,
    ) -> Option<Option<Assignment>> {
        if self.fixed == 0 && history.excludes(self, limit, budget)? {
            return Some(None);
        }

        let mut arcs = [[[NONE; PERIODS]; PRODUCTS]; CLIENTS];
        let learn = (self.fixed == 0).then_some(&mut *history);
        let bill = self.run(flow, &mut arcs, learn, budget)?;

        if bill >= limit {
            return Some(None);
        }

        let mut answer = self.plan;
        answer.bill = bill;

        for t in 0..self.trucks.days {
            let bit = 1 << t;

            if self.fixed & bit != 0 || self.reserved & bit != 0 || self.trucks.regular[t] < 2 {
                continue;
            }

            let mut used = 0;
            let mut total = 0;
            let mut weight = [0i64; CLIENTS];

            for (i, c) in self.class.customers.iter().enumerate() {
                if self.plan.stops[i].full & bit != 0 {
                    used |= 1u16 << i;

                    for p in &arcs[i][..c.count] {
                        weight[i] += flow.amount(p[t]);
                    }
                    total += weight[i];
                }
            }
            let cap = self.trucks.large[t];

            if total <= cap {
                answer.second[t] = 0;
                continue;
            }

            let mut fits = false;

            for part in partitions(used) {
                let mut sum = 0;
                let mut bits = part;

                while bits != 0 {
                    sum += weight[bits.trailing_zeros() as usize];
                    bits &= bits - 1;
                }
                if sum <= cap && total - sum <= cap {
                    fits = true;
                    answer.second[t] = part;
                    break;
                }
            }
            if fits {
                continue;
            }

            let mut best = None;
            let mut cap = limit;
            let allowed = if self.fixed == 0 {
                Some(history.splits(self, limit, t, used, budget)?)
            } else {
                None
            };

            self.fixed |= bit;

            for part in partitions(used) {
                if allowed.as_ref().is_some_and(|ok| !ok[usize::from(part)]) {
                    continue;
                }

                self.plan.second[t] = part;

                if let Some(hit) = self.fit(flow, history, cap, budget)? {
                    cap = hit.bill;
                    best = Some(hit);
                }
            }

            self.fixed &= !bit;
            self.plan.second[t] = 0;

            return Some(best);
        }

        Some(Some(answer))
    }
}

impl Trucks {
    pub(super) fn lift(
        &self,
        f: &Fleet,
        answer: &[Assignment; 2],
        flow: &mut Flow,
        budget: &mut Budget<'_>,
        width: usize,
    ) -> Option<Vec<f64>> {
        let mut x = vec![0.; width];
        let mut stocks = [[0i64; PRODUCTS]; PERIODS];
        let mut weight = [0; PRODUCTS];
        let used = answer.map(|a| a.stops.iter().fold(0, |mask, p| mask | p.full));

        for (i, &plan) in answer.iter().enumerate() {
            let reserved = if i == 0 { used[1] } else { 0 };
            let class = &self.classes[i];
            let mut fixed = 0;

            for (t, &count) in self.regular.iter().enumerate().take(self.days) {
                if count == 2 && reserved & (1 << t) == 0 {
                    fixed |= 1 << t;
                }
            }
            let trip = Trip {
                trucks: self,
                class,
                reserved,
                plan,
                fixed,
            };

            let mut arcs = [[[NONE; PERIODS]; PRODUCTS]; CLIENTS];

            if trip.run(flow, &mut arcs, None, budget)? != plan.bill {
                return None;
            }
            for (j, c) in class.customers.iter().enumerate() {
                let group = &f.groups[c.group];

                for (k, p) in c.products().iter().enumerate() {
                    weight[p.stock] = p.weight;
                    let mut sent = 0;

                    for (t, row) in stocks.iter_mut().enumerate().take(self.days) {
                        let b = &f.balances[t * f.n + group.streams[k]];

                        if plan.stops[j].visits(t) {
                            let volume = flow.amount(arcs[j][k][t]);
                            // A shared date leaves each class just one
                            // regular vehicle. The bound allowed the
                            // smaller class to use both. Any failure to
                            // lift leaves the valid lower bound intact.
                            let second = plan.second[t] & (1 << j) != 0;
                            let id = if plan.stops[j].small(t) {
                                0
                            } else if used[0] & used[1] & (1 << t) != 0 {
                                if second || self.regular[t] != 2 {
                                    return None;
                                }

                                2 - i
                            } else {
                                1 + usize::from(second)
                            };

                            let offer = &f.stops[c.stops[t][id] as usize];
                            x[offer.columns[k] as usize] = volume as f64 / p.weight as f64;
                            row[p.stock] += volume;
                            sent += volume;
                        }
                        x[b.column] = (b.amount as i64 * p.weight - sent) as f64 / p.weight as f64;
                    }
                }
            }
        }

        let pools = f.stocks.len() / f.days;
        let mut sent = [0; PRODUCTS];

        for (i, s) in f.stocks.iter().enumerate() {
            let k = i % pools;
            sent[k] += stocks[i / pools][k];

            if s.column != super::super::NONE {
                if weight[k] == 0 {
                    return None;
                }
                x[s.column] = (s.available * weight[k] - sent[k]) as f64 / weight[k] as f64;
            }
        }
        Some(x)
    }
}
