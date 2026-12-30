//! Capacity-aware prices for a reduced directed network.
//!
//! A quoted price buys a closed interval of inflows, including
//! fractional amounts. Its lower endpoint is the same for every
//! quote on that component. A leaf starts at zero. Series joins
//! intersect shifted intervals and parallel joins add intervals.
//! All endpoints stay integral. The cheapest bill is nondecreasing,
//! so only its changes need storage. Outward-rounded capacities
//! still give a lower bound, even if the original flow check fails.

use super::{Network, Split, Step};
use std::cmp::Reverse;

#[derive(Clone, Copy)]
struct Offer {
    limit: i32,
    price: u32,
    // At a parallel split, how much the second component can carry.
    right: i32,
}

#[derive(Clone, Copy, Default)]
struct Profile {
    minimum: i32,
    begin: usize,
    end: usize,
}

impl Profile {
    fn at(self, offers: &[Offer], amount: i32) -> Option<Offer> {
        if amount < self.minimum {
            return None;
        }
        let slice = &offers[self.begin..self.end];
        slice
            .get(slice.partition_point(|o| o.limit < amount))
            .copied()
    }
}

struct Table {
    offers: Vec<Offer>,
    total: i32,
    work: usize,
}

impl Table {
    fn series(&mut self, a: Profile, b: Profile, net: i32) -> Option<Profile> {
        // Increasing the input increases both path flows by the same
        // amount. Move directly to the next step on either path.
        self.work = self.work.checked_sub(a.end - a.begin + b.end - b.begin)?;
        let minimum = a.minimum.max(net + b.minimum);
        let begin = self.offers.len();
        let (mut i, mut j) = (a.begin, b.begin);

        while i < a.end && j < b.end {
            let (x, y) = (self.offers[i], self.offers[j]);
            let limit = x.limit.min(y.limit + net);

            if limit >= minimum {
                self.offers.push(Offer {
                    limit,
                    price: x.price + y.price,
                    right: 0,
                });
            }
            i += usize::from(x.limit == limit);
            j += usize::from(y.limit + net == limit);
        }
        let end = self.offers.len();
        (end > begin).then_some(Profile {
            minimum,
            begin,
            end,
        })
    }

    fn parallel(&mut self, a: Profile, b: Profile) -> Option<Profile> {
        let minimum = a.minimum + b.minimum;

        if minimum > self.total {
            return None;
        }

        let pairs = (a.end - a.begin).checked_mul(b.end - b.begin)?;
        self.work = self.work.checked_sub(pairs)?;
        let begin = self.offers.len();
        self.offers.reserve(pairs);

        for i in a.begin..a.end {
            let x = self.offers[i];

            for j in b.begin..b.end {
                let y = self.offers[j];
                self.offers.push(Offer {
                    limit: self.total.min(x.limit + y.limit),
                    price: x.price + y.price,
                    right: y.limit,
                });
            }
        }

        // A larger capacity at the same or a lower fee can replace
        // an offer for every admissible inflow.
        self.offers[begin..].sort_unstable_by_key(|o| (Reverse(o.limit), o.price));
        let mut end = begin;

        for i in begin..self.offers.len() {
            let quote = self.offers[i];

            if end == begin || quote.price < self.offers[end - 1].price {
                self.offers[end] = quote;
                end += 1;
            }
        }
        self.offers.truncate(end);
        self.offers[begin..].reverse();

        Some(Profile {
            minimum,
            begin,
            end,
        })
    }
}

// Splitting work across arcs can buy more capacity for a higher
// fixed charge. Only run this calculation when the cheapest route
// in the relaxation has too little capacity.
pub(super) fn expand(
    graph: &Network,
    history: &[Step],
    root: usize,
    input: i32,
    stop: &impl Fn() -> bool,
) -> Option<(u32, Vec<f64>)> {
    let n = graph.arcs.len();
    // In a directed series-parallel graph no arc carries more than
    // all external supply, including supply at internal vertices.
    let mut table = Table {
        total: graph.balance.iter().map(|&v| v.max(0) as i32).sum(),
        offers: Vec::with_capacity(n * 4),
        work: 1 << 18,
    };

    let mut slots = vec![Profile::default(); 2 * n];

    for a in &graph.arcs {
        let begin = table.offers.len();
        let limit = (a.capacity as i32).min(table.total);

        if a.cost != 0 && limit > 0 {
            table.offers.push(Offer {
                limit: 0,
                price: 0,
                right: 0,
            });
        }
        table.offers.push(Offer {
            limit,
            price: if limit > 0 { a.cost as u32 } else { 0 },
            right: 0,
        });
        slots[a.flow] = Profile {
            minimum: 0,
            begin,
            end: table.offers.len(),
        };
    }

    for step in history {
        if stop() {
            return None;
        }

        let (a, b) = (slots[step.left], slots[step.right]);
        let result = match step.split {
            Split::Series { net } => table.series(a, b, net)?,
            Split::Parallel { .. } => table.parallel(a, b)?,
        };
        // The left column carries the combined flow. The right
        // column retires here, so use its slot to remember the
        // profile needed to undo just this merge.
        slots[step.left] = result;
        slots[step.right] = result;
    }

    let best = slots[root].at(&table.offers, input)?.price;

    let mut x = vec![0.; 2 * n];
    x[root] = input as f64;

    for step in history.iter().rev() {
        let amount = x[step.left] as i32;
        let offer = slots[step.right].at(&table.offers, amount)?;
        step.restore_limit(&mut x, offer.right);
    }
    Some((best, x))
}
