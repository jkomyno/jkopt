//! Lower bounds on dispatch fees and the cost of delayed deliveries.
//!
//! Relax vehicle capacity and allow an open dispatch to clear every
//! compatible backlog. A delivery still needs a paid switch. A switch
//! shared by incompatible loads can pay for only one of them.

mod pool;
mod read;

use super::{Problem, rounding};

const DAYS: usize = 12;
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
    opening: u16,
    last: bool,
    charged: bool,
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
            if e.opening & mask != 0 {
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
        let mut bits = vec![0_u16; self.stages.len()];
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
                    let bit = &mut bits[s.group];
                    if *bit == 0 {
                        let j = fees.len() - start;
                        if j >= DAYS {
                            return None;
                        }
                        *bit = 1 << j;
                        fees.push(self.fees[s.group]);
                    }
                    saved += s.penalty;
                    if s.charged {
                        upper = upper.max(saved);
                    }
                    events.push(Event {
                        demand: s.demand,
                        saved,
                        opening: *bit,
                        last: i == end,
                        charged: s.charged,
                    });
                    tail = s.previous;
                }
            }
            work += (events.len() - from) << (fees.len() - start);
            groups.push((from..events.len(), start..fees.len()));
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
            for (range, charges) in &groups {
                let Some((value, amount)) =
                    bill(&events[range.clone()], &fees[charges.clone()], price, stop)
                else {
                    return best;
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

pub(super) fn lower(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<f64> {
    let series = read::series(p, ids, &stop)?;
    // No more than 512 demands, each at most 2^20, charged at most
    // 512 penalties of 2^20 each plus a single fee per event.
    // The highest tariff is one chain of penalties. The rebate
    // uses at most the sum of demands in the selected pools.
    let bound = series.price(&stop)?;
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
