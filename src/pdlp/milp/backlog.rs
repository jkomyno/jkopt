//! Lower bounds on dispatch fees and the cost of delayed deliveries.
//!
//! Relax vehicle capacity and allow an open dispatch to clear every
//! compatible backlog. A delivery still needs a paid switch. A switch
//! shared by incompatible loads can pay for only one of them.

mod read;

use super::{Problem, rounding};

const DAYS: usize = 12;
const LIMIT: usize = 512;

struct Stage {
    demand: i64,
    penalty: i64,
    previous: Option<usize>,
    group: usize,
}

struct Series {
    stages: Vec<Stage>,
    ends: Vec<(usize, usize)>,
    fees: Vec<i64>,
}

// Given the dispatches, serving each unit at its first opportunity
// minimizes its delay. Scan each chain backwards. A dispatch saves
// every penalty from its period through the end.
struct Event {
    demand: i64,
    saved: i64,
    opening: u16,
    last: bool,
}

impl Series {
    fn price(&self, stop: &impl Fn() -> bool) -> Option<i64> {
        let mut total = 0;
        let mut events = Vec::new();
        let mut bits = vec![0_u16; self.stages.len()];
        let mut work = 0;
        for ends in self.ends.chunk_by(|x, y| x.0 == y.0) {
            events.clear();
            let mut fees = [0; DAYS];
            let mut n = 0;
            for &(_, end) in ends {
                let mut tail = Some(end);
                let mut saved = 0;
                while let Some(i) = tail {
                    let s = &self.stages[i];
                    let bit = &mut bits[s.group];
                    if *bit == 0 {
                        *fees.get_mut(n)? = self.fees[s.group];
                        *bit = 1 << n;
                        n += 1;
                    }
                    saved += s.penalty;
                    events.push(Event {
                        demand: s.demand,
                        saved,
                        opening: *bit,
                        last: i == end,
                    });
                    tail = s.previous;
                }
            }

            work += events.len() << n;
            if work > 1_000_000 || stop() {
                return None;
            }
            let mut best = i64::MAX;
            for mask in 0_u16..1 << n {
                if mask.is_multiple_of(128) && stop() {
                    return None;
                }
                let mut cost = 0;
                let mut rest = mask;
                while rest != 0 {
                    cost += fees[rest.trailing_zeros() as usize];
                    rest &= rest - 1;
                }
                let mut saved = 0;
                for e in &events {
                    if e.last {
                        saved = 0;
                    }
                    if e.opening & mask != 0 {
                        saved = e.saved;
                    }
                    cost += e.demand * (e.saved - saved);
                }
                best = best.min(cost);
            }
            total += best;
        }
        Some(total)
    }
}

pub(super) fn lower(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<f64> {
    let series = read::series(p, ids, &stop)?;
    // No more than 512 demands, each at most 2^20, charged at most
    // 512 penalties of 2^20 each plus a single fee per event.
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
