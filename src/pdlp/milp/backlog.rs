//! Lower bounds on dispatch fees and the cost of delayed deliveries.
//!
//! Relax vehicle capacity and allow an open dispatch to clear every
//! compatible backlog. A delivery still needs a paid switch. A switch
//! shared by incompatible loads can pay for only one of them.

mod plan;
mod pool;
mod read;

use super::{Duration, Incumbent, Instant, MilpSolution, Problem, Settings, rounding};
pub(super) use plan::solve;

const DAYS: usize = 64;
const MASK_LIMIT: usize = 12;
const LIMIT: usize = 512;

struct Stage {
    demand: i64,
    penalty: i64,
    previous: Option<usize>,
    group: usize,
    charged: bool,
}

struct Series {
    stages: Vec<Stage>,
    ends: Vec<(usize, usize)>,
    fees: Vec<i64>,
    supply: i64,
}

// A unit delivered at a given event saves all remaining penalties on
// its chain. Take the greatest net savings available at or after the
// demand date, allowing the unit to stay unserved at zero savings.
struct Event {
    demand: i64,
    saved: i64,
    dispatch: u8,
    last: bool,
    charged: bool,
}

// Days run from the final date back to the first. A regular group
// has one dispatch per date, in the same order for every stream,
// and the same stock tariff at every date of a given stream.
fn regular(events: &[Event], days: usize) -> bool {
    events.len().is_multiple_of(days)
        && events.chunks_exact(days).all(|line| {
            line.iter().enumerate().all(|(i, e)| {
                e.dispatch as usize == i && e.last == (i == 0) && e.charged == line[0].charged
            })
        })
}

// When the stock tariff stays constant, the earliest available
// dispatch saves the most. Thus dates served by the same dispatch
// form an interval in every stream. A unit with nonpositive savings
// may remain unserved. Keep the cheapest partition of each suffix,
// recording consumption to price the next supply bound.
fn intervals(events: &[Event], fees: &[i64], price: i64) -> (i64, i64) {
    let n = fees.len();
    let mut best = [(0_i64, 0_i64); DAYS + 1];
    let mut delayed = 0;

    for i in 0..n {
        best[i + 1] = best[i + 1].min(best[i]);
        let mut next = (best[i].0 + fees[i], best[i].1);

        for k in i..n {
            for line in events.chunks_exact(n) {
                let start = &line[i];
                let net = start.saved - if start.charged { price } else { 0 };

                if k == i {
                    delayed += start.saved * start.demand;
                }
                if net > 0 {
                    next.0 -= net * line[k].demand;

                    if start.charged {
                        next.1 += line[k].demand;
                    }
                }
            }
            best[k + 1] = best[k + 1].min(next);
        }
    }
    (delayed + best[n].0, best[n].1)
}

fn bill(
    events: &[Event],
    fees: &[i64],
    price: i64,
    stop: &impl Fn() -> bool,
) -> Option<(i64, i64)> {
    let mut best = (i64::MAX, 0);

    for mask in 0_u16..1 << fees.len() {
        if mask.is_multiple_of(128) && stop() {
            return None;
        }

        let mut cost = 0;
        let mut usage = 0;
        let mut rest = mask;

        while rest != 0 {
            cost += fees[rest.trailing_zeros() as usize];
            rest &= rest - 1;
        }

        let mut savings = (0, false);

        for e in events {
            if e.last {
                savings = (0, false);
            }
            if mask & (1 << e.dispatch) != 0 {
                let net = e.saved - if e.charged { price } else { 0 };

                if net > savings.0 {
                    savings = (net, e.charged);
                }
            }
            cost += e.demand * (e.saved - savings.0);

            if savings.1 {
                usage += e.demand;
            }
        }
        best = best.min((cost, usage));
    }
    Some(best)
}

impl Series {
    fn price(&self, stop: &impl Fn() -> bool) -> Option<i64> {
        let mut events = Vec::with_capacity(self.stages.len());
        let mut fees = Vec::with_capacity(self.stages.len());
        let mut groups = Vec::new();

        let mut slots = vec![u8::MAX; self.stages.len()];
        let mut work = 0;
        let mut upper = 0;

        for ends in self.ends.chunk_by(|x, y| x.0 == y.0) {
            let from = events.len();
            let start = fees.len();

            for &(_, end) in ends {
                let mut tail = Some(end);
                let mut saved = 0;

                while let Some(i) = tail {
                    let s = &self.stages[i];
                    let slot = &mut slots[s.group];

                    if *slot == u8::MAX {
                        let j = fees.len() - start;

                        if j >= DAYS {
                            return None;
                        }

                        *slot = j as u8;
                        fees.push(self.fees[s.group]);
                    }

                    saved += s.penalty;

                    if s.charged {
                        upper = upper.max(saved);
                    }
                    events.push(Event {
                        demand: s.demand,
                        saved,
                        dispatch: *slot,
                        last: i == end,
                        charged: s.charged,
                    });
                    tail = s.previous;
                }
            }

            let n = fees.len() - start;
            let aligned = regular(&events[from..], n);
            let per_event = if aligned {
                n
            } else if n <= MASK_LIMIT {
                1 << n
            } else {
                return None;
            };
            work += (events.len() - from) * per_event;
            groups.push((from..events.len(), start..fees.len(), aligned));
        }

        // Charging any nonnegative price per scarce unit and rebating
        // the supply limit gives a lower bound. The minimum over all
        // schedules is concave in the price. Excess use is a supergradient.
        let mut best = None;
        let mut lower = 0;
        let mut price = 0;
        let mut remaining = 1_000_000;

        while work <= remaining {
            remaining -= work;
            let mut cost = -price * self.supply;
            let mut units = 0;

            for (range, charges, aligned) in &groups {
                let jobs = &events[range.clone()];
                let prices = &fees[charges.clone()];
                let (value, amount) = if *aligned {
                    if stop() {
                        return best;
                    }

                    intervals(jobs, prices, price)
                } else {
                    let Some(pair) = bill(jobs, prices, price, stop) else {
                        return best;
                    };
                    pair
                };
                cost += value;
                units += amount;
            }
            best = best.max(Some(cost));

            if units > self.supply {
                lower = price + 1;
            } else {
                upper = price - 1;
            }
            if lower > upper {
                break;
            }
            price = lower + (upper - lower) / 2;
        }
        best
    }
}

pub(super) struct Budget<'a> {
    pub(super) nodes: u64,
    pub(super) tolerance: f64,
    proof_only: bool,
    pub(super) iterations: u64,
    pub(super) stop: &'a dyn Fn() -> bool,
    pub(super) start: Instant,
    pub(super) first: Option<Duration>,
}

impl Budget<'_> {
    fn found(&mut self) {
        self.first = Some(self.start.elapsed());
    }

    fn node(&mut self) -> bool {
        if self.nodes == 0 || (self.stop)() {
            return false;
        }
        self.nodes -= 1;
        true
    }

    fn step(&mut self) -> bool {
        if self.iterations == 0 {
            return false;
        }
        self.iterations -= 1;
        true
    }
}

pub(super) struct Dispatch {
    pub(super) price: Option<f64>,
    pub(super) point: Option<Incumbent>,
    pub(super) extra: Option<Incumbent>,
    pub(super) first: Option<Duration>,
}

// Charge the same work in a normalized recognition pass and in
// the original tree. A retry may only finish on a complete proof.
pub(super) fn run(
    p: &Problem,
    ids: &[usize],
    limits: (&Settings, u64),
    start: Instant,
    result: &mut MilpSolution,
    proof_only: bool,
) -> Dispatch {
    let (settings, node_limit) = limits;
    // At most one root pricing attempt. A normalized visit can
    // already have spent the LP budget on this same assignment.
    let nodes = if result.nodes == 0 { node_limit } else { 0 };
    let mut budget = Budget {
        tolerance: settings.tolerance,
        nodes,
        iterations: settings.iteration_limit.saturating_sub(result.iterations),
        stop: &|| settings.expired(start),
        start,
        first: None,
        proof_only,
    };
    let (price, point, extra) = evaluate(p, ids, &mut budget);
    result.nodes += nodes - budget.nodes;
    result.iterations = settings.iteration_limit - budget.iterations;

    Dispatch {
        price,
        point,
        extra,
        first: budget.first,
    }
}

fn evaluate(
    p: &Problem,
    ids: &[usize],
    budget: &mut Budget<'_>,
) -> (Option<f64>, Option<Incumbent>, Option<Incumbent>) {
    let Some(orders) = read::orders(p, ids, false, &budget.stop) else {
        return (None, None, None);
    };
    let (point, extra, price) = plan::trial(p, ids, &orders, budget)
        .map_or((None, None, None), |(x, y, b)| (Some(x), y, b));

    let regular = if budget.proof_only {
        None
    } else {
        lower(p, orders, &budget.stop)
    };

    let price = price.map(|b| rounding::sum(p.sense().sign() * p.offset(), b).0);

    (
        price.into_iter().chain(regular).reduce(f64::max),
        point,
        extra,
    )
}

fn lower(p: &Problem, orders: read::Orders, stop: &impl Fn() -> bool) -> Option<f64> {
    let series = read::series(p, orders, stop)?;
    // No more than 512 demands, each at most 2^20, charged at most
    // 512 penalties of 2^20 each plus a single fee per event.
    // The highest tariff is one chain of penalties. The rebate
    // uses at most the sum of demands in the selected pools.
    let bound = series.price(stop)?;
    let value = bound as f64;
    let down = if value as i64 > bound {
        value.next_down()
    } else {
        value
    };
    Some(rounding::sum(p.sense().sign() * p.offset(), down).0)
}

#[cfg(test)]
mod tests;
