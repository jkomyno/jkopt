//! Small fixed-charge networks with a common calendar.
//!
//! Relax unused rows and bounds. Each period has one balance per
//! stream, a stock balance per pool and an integral capacity per
//! dispatch. After choosing the switches and one compatible mode per
//! dispatch, all its deliveries draw from one pool. Split it into an
//! incoming capacity arc and one outgoing arc per stream. With stock
//! carried forward and unfilled demand carried backward this is a flow
//! network with integral supplies and capacities. Thus an optimal
//! integral flow exists even for continuous delivery variables.
//!
//! Keep only the unfilled quantities. They determine all stocks by
//! conservation. Accept a proof only if a cheapest relaxed flow lifts
//! to an exactly feasible point at the same cost on all original rows.

mod calendar;
mod prices;
mod vehicles;

pub(super) use vehicles::trial;

use super::super::{Incumbent, candidate, links::gated_columns};
use super::{Problem, read};

const STREAMS: usize = 8;
const INF: i64 = i64::MAX / 2;

#[derive(Clone, Copy)]
struct Axis {
    step: usize,
    size: usize,
}

impl Axis {
    fn amount(self, state: usize) -> usize {
        state / self.step % self.size
    }
}

struct Balance {
    column: usize,
    amount: usize,
    penalty: i64,
    limit: usize,
}

struct Pool {
    streams: u32,
    column: usize,
    deficit: i64,
}

struct Dispatch {
    gate: u16,
    choice: u16,
    day: usize,
    fee: i64,
    capacity: usize,
    modes: [u8; 2],
    deliveries: [u16; STREAMS],
    rates: [u32; STREAMS],
}

struct Schedule {
    width: usize,
    axes: Vec<Axis>,
    balances: Vec<Balance>,
    pools: Vec<Pool>,
    fleet: Vec<Dispatch>,
}

fn members(set: impl Into<u32>) -> impl Iterator<Item = usize> {
    let mut set = set.into();
    std::iter::from_fn(move || {
        if set == 0 {
            return None;
        }
        let bit = set.trailing_zeros() as usize;
        set &= set - 1;
        Some(bit)
    })
}

// A group of competing offers reads a common set of prices. Only
// the cheapest offer and its input state matter for reconstruction.
// Encode (offer, state) in one word when possible, two otherwise.
fn words(offers: usize, states: usize) -> usize {
    if offers * states <= 1 << 16 {
        states
    } else {
        2 * states
    }
}

struct Choices<'a> {
    cost: &'a mut [i64],
    winner: &'a mut [u16],
    offer: usize,
}

impl Choices<'_> {
    fn record(&mut self, i: usize, source: u16, price: i64) {
        if price < self.cost[i] {
            self.cost[i] = price;
            let states = self.cost.len();
            let key = self.offer * states + source as usize;
            self.winner[i] = key as u16;

            if self.winner.len() > states {
                self.winner[i + states] = (key >> 16) as u16;
            }
        }
    }
}

impl Dispatch {
    fn alternatives(&self, other: &Self) -> bool {
        self.choice != 0 && self.day == other.day && self.choice == other.choice
    }

    // For a delivery from backlog b to a, the charge is rate·(b-a).
    // Adding rate·b to every source price leaves just one fixed fee
    // inside the minimum. Then subtract rate·a at each destination.
    fn translate(&self, axes: &[Axis], cost: &mut [i64], sign: i64) {
        for (&rate, a) in self.rates.iter().zip(axes) {
            if rate != 0 {
                let step = sign * i64::from(rate);

                for (i, c) in cost.iter_mut().enumerate() {
                    *c += step * a.amount(i) as i64;
                }
            }
        }
    }

    // All nonempty loads now have the same fee. In each pass extend
    // the cheapest reachable source by one more unit along any allowed
    // stream. Read larger indices first as sources, before overwriting
    // them. Retain one predecessor per dispatch and destination.
    fn apply(
        &self,
        axes: &[Axis],
        cost: &mut [i64],
        options: Option<Choices<'_>>,
        via: &mut [u16],
        reach: &mut [u16],
        stop: &impl Fn() -> bool,
    ) -> Option<()> {
        self.translate(axes, cost, 1);
        let extend = |mode, reach: &mut [u16]| {
            for pass in 0..self.capacity {
                if pass.is_multiple_of(32) && stop() {
                    return None;
                }

                let mut better = false;

                for i in 0..reach.len() {
                    let mut source = reach[i];

                    for j in members(mode) {
                        let a = axes[j];

                        if i + a.step < reach.len() && a.amount(i) + 1 < a.size {
                            let from = reach[i + a.step];

                            if cost[from as usize] < cost[source as usize] {
                                source = from;
                            }
                        }
                    }
                    better |= source != reach[i];
                    reach[i] = source;
                }
                if !better {
                    break;
                }
            }
            Some(())
        };
        // Use the predecessor slice as the working table. A second
        // table is needed only for a competing incompatible mode.
        extend(self.modes[0], via)?;

        if self.modes[1] != 0 {
            let other = &mut reach[..via.len()];

            for (i, v) in other.iter_mut().enumerate() {
                *v = i as u16;
            }
            extend(self.modes[1], other)?;

            for (v, &from) in via.iter_mut().zip(other.iter()) {
                if cost[from as usize] < cost[*v as usize] {
                    *v = from;
                }
            }
        }

        if let Some(mut out) = options {
            self.translate(axes, out.cost, 1);

            for (i, &from) in via.iter().enumerate() {
                out.record(i, from, cost[from as usize] + self.fee);
            }
            self.translate(axes, out.cost, -1);
        } else {
            for (i, v) in via.iter_mut().enumerate() {
                let price = cost[*v as usize] + self.fee;

                if price < cost[i] {
                    cost[i] = price;
                } else {
                    *v = i as u16;
                }
            }
        }

        self.translate(axes, cost, -1);
        Some(())
    }
}

impl Schedule {
    fn shift(&self, today: &[Balance]) -> usize {
        today
            .iter()
            .zip(&self.axes)
            .map(|(b, a)| b.amount * a.step)
            .sum()
    }

    fn stock(&self, pool: &Pool, state: usize) -> i64 {
        members(pool.streams)
            .map(|j| self.axes[j].amount(state) as i64)
            .sum::<i64>()
            - pool.deficit
    }

    fn fill(&self, x: &mut [f64], stop: &impl Fn() -> bool) -> Option<i64> {
        let n = self.axes.len();
        let per_day = self.pools.len() / (self.balances.len() / n);
        let mut cost = Vec::with_capacity(self.width);
        cost.push(0);
        // No date can end with more unserved units than have arrived.
        // The encoded cumulative demand bounds the entire active prefix.
        let mut sizes = self.balances.chunks_exact(n).map(|day| self.shift(day));
        let mut next_day = 0;
        let mut active = 1;
        let mut cells = 0;
        let groups = || self.fleet.chunk_by(Dispatch::alternatives);
        let mut scratch = 0;

        for offers in groups() {
            while next_day <= offers[0].day {
                active += sizes.next()?;
                next_day += 1;
            }
            cells += words(offers.len(), active);
            let split = offers.iter().any(|d| d.modes[1] != 0);
            scratch = scratch.max(active * (usize::from(split) + usize::from(offers.len() > 1)));
        }
        let mut trace = vec![0u16; cells + scratch];
        let (trace, work) = trace.split_at_mut(cells);
        let mut cursor = 0;
        let mut options = Vec::new();
        let mut forward = groups().peekable();

        for (day, today) in self.balances.chunks_exact(n).enumerate() {
            if stop() {
                return None;
            }

            // Each coordinate is bounded by the cumulative demand
            // so adding today's demand cannot carry into another axis.
            let shift = self.shift(today);
            let previous = cost.len();
            cost.resize(previous + shift, INF);
            cost.copy_within(..previous, shift);
            cost[..shift].fill(INF);

            while let Some(offers) = forward.next_if(|group| group[0].day == day) {
                // Alternatives read the same incoming prices and
                // compete for a single outgoing price per state.
                let stride = cost.len();
                let start = cursor;
                cursor += words(offers.len(), stride);
                let winner = &mut trace[start..cursor];
                let reset = |v: &mut [u16]| {
                    for (i, word) in v.iter_mut().enumerate() {
                        *word = i as u16;
                    }
                };
                reset(&mut winner[..stride]);

                if offers.len() == 1 {
                    offers[0].apply(&self.axes, &mut cost, None, winner, work, stop)?;
                    continue;
                }

                if options.capacity() == 0 {
                    options.reserve_exact(self.width);
                }
                options.clone_from(&cost);
                let (via, reach) = work.split_at_mut(stride);

                for (offer, d) in offers.iter().enumerate() {
                    reset(via);

                    let choices = Choices {
                        cost: &mut options,
                        winner,
                        offer,
                    };
                    d.apply(&self.axes, &mut cost, Some(choices), via, reach, stop)?;
                }
                std::mem::swap(&mut cost, &mut options);
            }

            let pools = &self.pools[day * per_day..][..per_day];

            for (i, bill) in cost.iter_mut().enumerate() {
                if *bill == INF {
                    continue;
                }

                if pools.iter().any(|pool| self.stock(pool, i) < 0) {
                    *bill = INF;
                    continue;
                }

                for (b, a) in today.iter().zip(&self.axes) {
                    let q = a.amount(i);

                    if q > b.limit {
                        *bill = INF;
                        break;
                    }

                    *bill += q as i64 * b.penalty;
                }
            }
        }

        let (mut state, &best) = cost.iter().enumerate().min_by_key(|&(_, v)| v)?;

        if best == INF {
            return None;
        }

        let mut reverse = groups().rev().peekable();
        let mut stride = self.width;

        for (day, today) in self.balances.chunks_exact(n).enumerate().rev() {
            for (b, a) in today.iter().zip(&self.axes) {
                x[b.column] = a.amount(state) as f64;
            }
            for pool in &self.pools[day * per_day..][..per_day] {
                if pool.column != read::NONE {
                    x[pool.column] = self.stock(pool, state) as f64;
                }
            }

            while let Some(offers) = reverse.next_if(|g| g[0].day == day) {
                let size = words(offers.len(), stride);
                cursor -= size;
                let mut key = trace[cursor + state] as usize;

                if size > stride {
                    key |= (trace[cursor + state + stride] as usize) << 16;
                }
                let before = key % stride;

                if state == before {
                    continue;
                }

                let d = &offers[key / stride];
                x[d.gate as usize] = 1.;

                for j in members(d.modes[0] | d.modes[1]) {
                    let a = self.axes[j];
                    x[d.deliveries[j] as usize] = (a.amount(before) - a.amount(state)) as f64;
                }

                state = before;
            }

            let shift = self.shift(today);
            state -= shift;
            stride -= shift;
        }

        Some(best)
    }
}

fn activate(p: &Problem, integer: &[bool], x: &mut [f64]) {
    for i in 0..p.num_rows() {
        if let Some((gate, mut flows)) = gated_columns(p, integer, i)
            && flows.any(|j| x[j] > 0.)
        {
            x[gate] = 1.;
        }
    }
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    tolerance: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    direct(p, ids, tolerance, &stop).or_else(|| prices::solve(p, ids, tolerance, &stop))
}

fn direct(
    p: &Problem,
    ids: &[usize],
    tolerance: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    // Prices are integral and at most 2^20. At most 1024 priced
    // columns each carry at most 8191 units, so the sum is exact.
    if p.num_vars() > 1024 {
        return None;
    }
    let (schedule, integer) = {
        let orders = read::orders(p, ids, true, &stop)?;
        let Some(schedule) = Schedule::read(p, &orders) else {
            return vehicles::proof::space::solve(p, ids, &orders, tolerance, &stop);
        };
        (schedule, orders.integer)
    };
    let shared = schedule.fleet.iter().any(|d| d.choice != 0);
    lift(schedule, integer, p, ids, &stop).or_else(|| {
        // Whole units can overstate capacity when an item occupies
        // several units of space. Retry with actual volumes only if
        // the cheapest whole-load plan could not be lifted. Rebuild
        // the column map here so it stays out of both search tables.
        if !shared || stop() {
            return None;
        }
        let orders = read::orders(p, ids, true, &stop)?;
        vehicles::proof::space::solve(p, ids, &orders, tolerance, &stop)
    })
}

fn lift(
    schedule: Schedule,
    integer: Vec<bool>,
    p: &Problem,
    ids: &[usize],
    stop: &impl Fn() -> bool,
) -> Option<Incumbent> {
    let mut x = vec![0.; p.num_vars()];
    let price = schedule.fill(&mut x, stop)?;

    activate(p, &integer, &mut x);
    let sign = p.sense().sign();
    // Check the linear part first. An offset large enough to round
    // away a missed fee must never turn a relaxation into a proof.
    let mut bill = 0;

    for (&c, &q) in p.objective().iter().zip(&x) {
        if c != 0. && q != 0. {
            bill += read::small(sign * c)? * read::small(q)?;
        }
    }
    if bill != price || stop() {
        return None;
    }

    let point = candidate(p, x, ids, 0.)?;
    (sign * point.objective == price as f64 + sign * p.offset()).then_some(point)
}
