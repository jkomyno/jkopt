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
    // A bit for each customer using the second regular truck.
    pub(super) second: [u8; PERIODS],
    pub(super) direct: bool,
    pub(super) bill: i64,
}

const _: () = assert!(CLIENTS <= u8::BITS as usize);

impl Assignment {
    pub(super) fn regular(&self) -> u16 {
        self.stops.iter().fold(0, |mask, p| mask | p.full)
    }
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
    recent: [Assignment; 24],
    saved: usize,
}

impl<'a> Unreserved<'a> {
    pub(super) fn new(trucks: &'a Trucks) -> Self {
        Self {
            trucks,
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

        let answer = trip.fit(flow, history, limit, budget)?;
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

pub(super) type Loads = [[u32; PERIODS]; CLIENTS * PRODUCTS];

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

    // When both stock and trucks are scarce this shortcut usually
    // fails. Reuse an existing tariff or solve the flow directly.
    fn try_independent(&self) -> bool {
        let c = self.class;

        if c.demand.iter().zip(c.supply).all(|(&q, s)| q <= s) {
            return true;
        }
        let volume = c.volume();
        (0..self.trucks.days).all(|t| self.trucks.large[t] >= volume)
    }

    // Ignoring capacities, the earliest available visit is best
    // for every order. Assign each stock pool to these claims from
    // highest to lowest saving. If the loads fit one vehicle at each
    // stop, they realize the resulting bound without a flow solve.
    pub(super) fn independent(
        &self,
        mut ship: impl FnMut(usize, usize, i64),
    ) -> Option<(Assignment, [u32; PRODUCTS])> {
        let data = self.trucks;
        let mut regular = data.large;
        let mut small = data.capacity.map(|r| r[0]);

        for (t, v) in regular.iter_mut().enumerate().take(data.days) {
            if data.regular[t] == 1 && self.reserved & (1 << t) != 0 {
                *v = 0;
            }
        }

        // At most eight periods with per-period demands and
        // penalties at most 2^20, so their sums fit in u32.
        #[derive(Default, Copy, Clone)]
        struct Claim {
            value: u32,
            due: u32,
            stock: u8,
            day: u8,
            cheap: bool,
            stream: u8,
        }

        let mut claims = [Claim::default(); CLIENTS * PRODUCTS * PERIODS];
        let mut n = 0;

        for (j, (c, &stops)) in self
            .class
            .customers
            .iter()
            .zip(&self.plan.stops)
            .enumerate()
        {
            for (i, p) in c.products().iter().enumerate() {
                let mut due = 0;

                for t in 0..data.days {
                    due += p.demand[t];

                    if due > 0 && stops.visits(t) && p.saved[t] > 0 {
                        claims[n] = Claim {
                            value: p.saved[t] as u32,
                            due: due as u32,
                            stock: p.stock as u8,
                            day: t as u8,
                            cheap: stops.small(t),
                            stream: (j * PRODUCTS + i) as u8,
                        };

                        n += 1;
                        due = 0;
                    }
                }
            }
        }

        let mut rates = [0; PRODUCTS];
        let mut stock = self.class.supply;
        let mut plan = self.plan;
        plan.bill = self.base();
        plan.direct = true;
        claims[..n].sort_unstable_by_key(|r| std::cmp::Reverse(r.value));

        for r in &claims[..n] {
            let k = usize::from(r.stock);
            let t = usize::from(r.day);
            let q = i64::from(r.due).min(stock[k]);
            stock[k] -= q;

            // Keep the marginal value of the first unit displaced
            // from each pool, in volume units as in the flow dual.
            if q < i64::from(r.due) && rates[k] == 0 {
                let v = i64::from(r.value) * (data.scale / self.class.weight[k]);
                rates[k] = u32::try_from(v).unwrap_or(u32::MAX);
            }

            let left = if r.cheap {
                &mut small[t]
            } else {
                &mut regular[t]
            };
            *left -= q * self.class.weight[k];

            if *left < 0 {
                return None;
            }

            ship(usize::from(r.stream), t, q * self.class.weight[k]);
            plan.bill -= q * i64::from(r.value) * data.scale;
        }

        Some((plan, rates))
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
        self.fit_into(flow, history, limit, budget, None)
    }

    pub(super) fn fit_into(
        &mut self,
        flow: &mut Flow,
        history: &mut History,
        limit: i64,
        budget: &mut Budget<'_>,
        mut loads: Option<&mut Loads>,
    ) -> Option<Option<Assignment>> {
        if self.fixed == 0 && self.try_independent() {
            if !budget.step() {
                return None;
            }

            if let Some((plan, rates)) = self.independent(|_, _, _| {}) {
                history.stock(rates);
                return Some((plan.bill < limit).then_some(plan));
            }
        }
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
        answer.direct = false;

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
                    answer.second[t] = part as u8;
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

                self.plan.second[t] = part as u8;

                if let Some(hit) =
                    self.fit_into(flow, history, cap, budget, loads.as_deref_mut())?
                {
                    cap = hit.bill;
                    best = Some(hit);
                }
            }

            self.fixed &= !bit;
            self.plan.second[t] = 0;

            return Some(best);
        }

        // At each split a later accepted child must beat every
        // earlier one. The last accepted leaf supplies the winning
        // loads, even if a later rejected child overwrites the flow.
        if let Some(q) = loads {
            for (j, c) in self.class.customers.iter().enumerate() {
                for k in 0..c.count {
                    for (t, &id) in arcs[j][k][..self.trucks.days].iter().enumerate() {
                        if id != NONE {
                            // Even the combined capacity of two regular
                            // vehicles is bounded by 2^21 volume units.
                            q[j * PRODUCTS + k][t] = flow.amount(id) as u32;
                        }
                    }
                }
            }
        }

        Some(Some(answer))
    }
}

impl Trucks {
    pub(super) fn lift(
        &self,
        f: &Fleet,
        answer: &[Assignment; 2],
        w: &mut super::search::Workspace,
        budget: &mut Budget<'_>,
        width: usize,
    ) -> Option<Vec<f64>> {
        let mut x = vec![0.; width];
        let mut stocks = [[0i64; PRODUCTS]; PERIODS];
        let mut weight = [0; PRODUCTS];
        let used = answer.map(|a| a.regular());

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

            // An independent assignment already fitted the truck
            // and stock relaxation. Repeat the same priority order,
            // then check actual dates and vehicles on the lifted point.
            let mut quantity = [[0; PERIODS]; CLIENTS * PRODUCTS];

            if plan.direct {
                if !budget.step() {
                    return None;
                }

                let (x, _) = trip.independent(|j, t, v| quantity[j][t] = v)?;

                if x.bill != plan.bill {
                    return None;
                }
            } else if i == 1 && trip.run(&mut w.flow, &mut arcs, None, budget)? != plan.bill {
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
                            let volume = if plan.direct {
                                quantity[j * PRODUCTS + k][t]
                            } else if i == 0 {
                                i64::from(w.loads[j * PRODUCTS + k][t])
                            } else {
                                w.flow.amount(arcs[j][k][t])
                            };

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

#[cfg(test)]
mod tests {
    use super::super::{Customer, tests::single_date};
    use super::*;

    #[test]
    fn stock_priority_matches_volume_flow_for_every_returned_plan() {
        let mut flow = Flow::default();
        let mut plenty = 0;
        let mut scarce = 0;

        for seed in 0..256 {
            let mut data = single_date(seed);
            data.days = 4;
            let g = &mut data.classes[0];
            g.customers.clear();
            g.base = 0;
            g.demand = [0; PRODUCTS];
            g.weight = [2, 3, 0, 0];
            g.supply = [seed % 27 + 1, 21 + seed % 9, 0, 0];
            let mut plan = Assignment::default();

            for (j, stops) in plan.stops.iter_mut().enumerate().take(4) {
                let mut c = Customer {
                    count: 2,
                    ..Default::default()
                };

                for t in (0..data.days).rev() {
                    let r = seed * 17 + 13 * j as i64 + 19 * t as i64;
                    c.fee[0][t] = r % 9;
                    c.fee[1][t] = 1 + r % 13;

                    if r % 4 == 0 {
                        stops.cheap |= 1 << t;
                    } else if r % 4 != 3 {
                        stops.full |= 1 << t;
                    }

                    for (k, p) in c.items[..2].iter_mut().enumerate() {
                        p.stock = k;
                        p.weight = g.weight[k];
                        p.demand[t] = (3 * r + k as i64) % 4;
                        p.saved[t] = p.saved[t + 1] + (r + 3 * k as i64) % 11;
                        g.demand[k] += p.demand[t];
                        g.base += p.demand[t] * p.saved[t];
                    }
                }
                g.customers.push(c);
            }
            if seed % 3 == 0 {
                g.supply = g.demand;
            }

            for room in [5, 105] {
                data.large = [room; PERIODS];
                data.capacity = [[room, 0, 0]; PERIODS];
                let trip = Trip {
                    trucks: &data,
                    class: &data.classes[0],
                    plan,
                    reserved: seed as u16 & 15,
                    fixed: 0,
                };

                let mut history = History::default();
                let mut sent = [[0; PERIODS]; CLIENTS * PRODUCTS];
                let Some((answer, rates)) = trip.independent(|i, t, v| sent[i][t] = v) else {
                    continue;
                };

                let mut reconstructed = trip.base();

                for (j, c) in trip.class.customers.iter().enumerate() {
                    for (k, p) in c.products().iter().enumerate() {
                        let mut due = 0;

                        for (t, &volume) in
                            sent[j * PRODUCTS + k].iter().enumerate().take(data.days)
                        {
                            due += p.demand[t] * p.weight - volume;
                            assert!(due >= 0);
                            assert!(volume == 0 || plan.stops[j].visits(t));
                            reconstructed -= volume * p.saved[t] * (data.scale / p.weight);
                        }
                    }
                }
                assert_eq!(reconstructed, answer.bill);
                history.stock(rates);

                let mut arcs = [[[NONE; PERIODS]; PRODUCTS]; CLIENTS];
                let mut budget = super::super::tests::budget();
                let cost = trip.run(&mut flow, &mut arcs, None, &mut budget).unwrap();
                assert_eq!(history.excludes(&trip, cost, &mut budget), Some(true));
                assert_eq!(history.excludes(&trip, cost + 1, &mut budget), Some(false));
                assert_eq!(answer.bill, cost, "{seed} {room}");

                if seed % 3 == 0 {
                    plenty += 1;
                } else {
                    scarce += 1;
                }
            }
        }
        assert!(plenty > 25 && scarce > 50, "{plenty} {scarce}");
    }
}
