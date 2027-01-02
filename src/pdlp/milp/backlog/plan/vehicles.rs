//! Construct a feasible schedule when several customers share
//! capacity and the full backlog table would be too wide. Group
//! compatible loads that can share a stop fee. Replan one group
//! against the unused space and inventory left by all other groups.
//! This initial solution is a heuristic. A separate pricing pass
//! proves bounds when two classes share compatible fleets.

mod combinations;
mod exchange;
pub(super) mod proof;
mod read;

pub(super) use combinations::combinations;

use super::super::super::{Incumbent, candidate};
use super::super::Budget;
use super::read::{NONE, Orders};
use super::{Balance, Problem, calendar, members};

const ITEMS: usize = 4;
const DATES: usize = 12;

type Quantities = [i64; ITEMS];

#[derive(Default, Clone, Copy)]
struct Vehicle {
    free: i64,
    mode: i32,
    used: i32,
}

struct Stop {
    gate: u16,
    mask: u32,
    day: usize,
    vehicle: usize,
    mode: i32,
    fee: i64,
    weight: Quantities,
    columns: [u16; ITEMS],
}

struct Group {
    streams: [usize; ITEMS],
    sources: [usize; ITEMS],
    len: usize,
    first: usize,
    end: usize,
    priority: (i64, i64),
}

struct Stock {
    column: usize,
    available: i64,
}

struct Fleet {
    n: usize,
    days: usize,
    // At each date store cumulative demand and the penalty saved
    // by delivering one unit now rather than leaving it unfilled.
    balances: Vec<Balance>,
    stocks: Vec<Stock>,
    vehicles: Vec<Vehicle>,
    stops: Vec<Stop>,
    groups: Vec<Group>,
}

#[derive(Default, Clone, Copy)]
struct Pick {
    // At most 8192 stops. Unit weights are positive integers and
    // a vehicle has at most 2^20 space available per date.
    stop: u16,
    loads: [u32; ITEMS],
}

#[derive(Default, Clone, Copy)]
struct Day {
    demand: Quantities,
    value: Quantities,
    supply: Quantities,
    first: usize,
    end: usize,
}

struct Search<'a, F> {
    fleet: &'a Fleet,
    group: &'a Group,
    days: [Day; DATES],
    current: [Pick; DATES],
    best: [Pick; DATES],
    profit: i64,
    left: usize,
    stop: &'a F,
}

impl<F: Fn() -> bool> Search<'_, F> {
    // Try filling the highest priority product first, then rotate the
    // starting product. These are candidate loads, not a discretization
    // of the feasible region for proving optimality.
    fn load(
        &self,
        day: &Day,
        offer: &Stop,
        sent: Quantities,
        mut space: i64,
        first: usize,
    ) -> (i64, Quantities) {
        let n = self.group.len;
        let mut load = [0; ITEMS];
        let mut gain = -offer.fee;

        for r in 0..n {
            let k = (first + r) % n;
            let source = self.group.sources[k];
            let mut available = day.supply[k];

            for j in 0..n {
                if self.group.sources[j] == source {
                    available -= sent[j] + load[j];
                }
            }
            let amount = (day.demand[k] - sent[k])
                .min(available)
                .min(space / offer.weight[k]);
            load[k] = amount;
            space -= amount * offer.weight[k];
            gain += amount * day.value[k];
        }
        (gain, load)
    }

    fn extend(&mut self, t: usize, sent: Quantities, earned: i64) {
        if self.left == 0 {
            return;
        }
        self.left -= 1;

        if self.left.is_multiple_of(256) && (self.stop)() {
            self.left = 0;
            return;
        }
        if earned > self.profit {
            self.profit = earned;
            self.best[..t].copy_from_slice(&self.current[..t]);
            self.best[t..].fill(Pick::default());
        }
        if t >= self.fleet.days {
            return;
        }
        let today = self.days[t];
        let last = self.days[self.fleet.days - 1];
        let remaining = (0..self.group.len)
            .map(|k| (last.demand[k].min(last.supply[k]) - sent[k]) * today.value[k])
            .sum::<i64>();

        if earned + remaining <= self.profit {
            return;
        }

        let mut largest = 0;

        for j in today.first..today.end {
            let offer = &self.fleet.stops[j];
            let carrier = self.fleet.vehicles[offer.vehicle];

            // Offers are in ascending fee order. Avoid retrying a
            // smaller vehicle after a no more expensive larger one.
            if carrier.free <= largest || (carrier.mode != 0 && carrier.mode != offer.mode) {
                continue;
            }
            largest = carrier.free;
            let mut previous = [0; ITEMS];

            for first in 0..self.group.len {
                let (gain, loads) = self.load(&today, offer, sent, carrier.free, first);

                if gain <= 0 || loads == previous {
                    continue;
                }
                previous = loads;
                let mut next = sent;

                for (a, b) in next.iter_mut().zip(loads) {
                    *a += b;
                }

                self.current[t] = Pick {
                    stop: j as u16,
                    loads: loads.map(|v| v as u32),
                };
                self.extend(t + 1, next, earned + gain);
            }
        }

        self.current[t] = Pick::default();
        self.extend(t + 1, sent, earned);
    }
}

impl Fleet {
    fn schedule(&self, group: &Group, stop: &impl Fn() -> bool) -> (i64, [Pick; DATES], usize) {
        let mut days = [Day::default(); DATES];
        let mut end = group.end;
        let mut free = [i64::MAX; ITEMS];
        let pools = self.stocks.len() / self.days;

        for t in (0..self.days).rev() {
            let day = &mut days[t];
            day.end = end;

            while end > group.first && self.stops[end - 1].day == t {
                end -= 1;
            }
            day.first = end;

            // Deliveries today must also leave enough inventory to
            // honor every later reservation. Take the suffix minimum.
            for (k, v) in free.iter_mut().enumerate().take(group.len) {
                let b = &self.balances[self.n * t + group.streams[k]];
                day.demand[k] = b.amount as i64;
                day.value[k] = b.penalty;
                *v = (*v).min(self.stocks[pools * t + group.sources[k]].available);
                day.supply[k] = *v;
            }
        }
        let mut search = Search {
            fleet: self,
            group,
            days,
            current: [Pick::default(); DATES],
            best: [Pick::default(); DATES],
            profit: 0,
            left: 8192,
            stop,
        };
        search.extend(0, [0; ITEMS], 0);
        (search.profit, search.best, 8192 - search.left)
    }

    fn reserve(&mut self, g: usize, picks: &[Pick], factor: i32) {
        let pools = self.stocks.len() / self.days;

        for pick in picks {
            let offer = &self.stops[pick.stop as usize];

            for (j, &load) in pick.loads.iter().enumerate().filter(|&(_, &q)| q > 0) {
                let q = i64::from(load) * i64::from(factor);
                let truck = &mut self.vehicles[offer.vehicle];
                truck.free -= offer.weight[j] * q;
                truck.used += factor;
                truck.mode = if truck.used == 0 { 0 } else { offer.mode };

                for t in offer.day..self.days {
                    self.stocks[t * pools + self.groups[g].sources[j]].available -= q;
                }
            }
        }
    }

    fn lift(&self, x: &mut [f64], plans: &[exchange::Plan]) {
        for b in &self.balances {
            x[b.column] = b.amount as f64;
        }

        for (g, plan) in plans.iter().enumerate() {
            for pick in &plan.picks {
                let offer = &self.stops[pick.stop as usize];

                for (j, &q) in pick.loads.iter().enumerate().filter(|&(_, &q)| q > 0) {
                    x[offer.columns[j] as usize] = q as f64;

                    for t in offer.day..self.days {
                        x[self.balances[t * self.n + self.groups[g].streams[j]].column] -= q as f64;
                    }
                }
            }
        }

        for stock in &self.stocks {
            if stock.column != NONE {
                x[stock.column] = stock.available as f64;
            }
        }
    }
}

pub(in crate::pdlp::milp::backlog) fn trial(
    p: &Problem,
    ids: &[usize],
    o: &Orders,
    budget: &mut Budget<'_>,
) -> Option<(Incumbent, Option<Incumbent>, Option<f64>)> {
    let stop = budget.stop;
    let mut fleet = Fleet::read(p, o)?;
    let pricing = proof::Trucks::prepare(&fleet, budget);

    if budget.proof_only && pricing.is_none() {
        return None;
    }

    let n = fleet.groups.len();
    let mut plans = vec![exchange::Plan::default(); 2 * n + n.min(exchange::BATCH)];
    let (best, scratch) = plans.split_at_mut(n);
    let point = |fleet: &Fleet, plans: &[exchange::Plan]| {
        let mut x = vec![0.; p.num_vars()];
        fleet.lift(&mut x, plans);
        super::activate(p, &o.integer, &mut x);
        candidate(p, x, ids, 0.)
    };
    fleet.seed(best, &stop)?;
    let mut first = point(&fleet, best)?;

    budget.found();

    let mut lower = None;

    if let Some(data) = pricing {
        for (g, plan) in best.iter().enumerate() {
            fleet.reserve(g, &plan.picks, -1);
        }
        if let Some((value, witness)) = proof::price(&data, &fleet, budget, p.num_vars()) {
            lower = Some(value);

            if let Some(mut x) = witness {
                super::activate(p, &o.integer, &mut x);
                let sign = p.sense().sign();

                if let Some(point) = candidate(p, x, ids, budget.tolerance.min(1e-8))
                    && sign * (point.objective - first.objective) < 0.
                {
                    first = point;
                }
            }
            if p.sense().sign() * (first.objective - p.offset()) <= value {
                return Some((first, None, lower));
            }
        }
        for (g, plan) in best.iter().enumerate() {
            fleet.reserve(g, &plan.picks, 1);
        }
    }

    if budget.proof_only {
        return lower.map(|value| (first, None, Some(value)));
    }

    let extra = if fleet.exchange(best, scratch, &stop) {
        point(&fleet, best)
    } else {
        None
    };
    Some((first, extra, lower))
}
