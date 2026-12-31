//! Prefix prices for a prescribed next setup date.
//!
//! Given setup dates, provisionally supply each demand at its last
//! available setup. With nonnegative costs for advancing a unit this
//! is cheapest before coupling the products through the shared line.

use super::{HIGH, Model, PERIODS, SCALE};

#[derive(Clone, Copy, Default)]
pub(super) struct Offer {
    // Relative to skipping this setup. A negative value favors opening.
    pub(super) difference: i64,
    pub(super) load: u32,
    pub(super) credit: u32,
}

pub(super) struct Prices {
    pub(super) base: i64,
    pub(super) toll: [i64; PERIODS],
    pub(super) minimum: [i64; PERIODS],
    pub(super) head: i64,
    stride: usize,
    offers: Vec<Offer>,
}

fn advance(model: &Model, j: usize, t: usize) -> Option<i64> {
    let [_, _, _, unit, hold, _] = model.at(j, t - 1).stage.data;
    let later = model.at(j, t).stage.data[3];
    (unit + hold).checked_sub(later).map(i64::from)
}

// A typical first period has less freedom than the others. It
// cannot transfer any demand to earlier periods. For each item,
// fix its next setup after period zero at e (or no further one).
// The minimum path cost under this choice, less the independent
// minimum, is the marginal cost of that e. A single knapsack
// combines the marginals with the price of spare capacity.
//
// Keep the resulting bound in the root. Take up to that amount
// from each marginal and refund it at the last search layer.
// Truncation is safe because all marginals and spare charges
// are nonnegative.
fn first(model: &Model, offers: &mut [Offer], stride: usize, toll: i64) -> i64 {
    let n = model.capacity.len();
    let capacity = model.capacity[0] as usize;

    if capacity > 4096 {
        return 0;
    }
    let mut row = vec![u32::MAX; capacity + 1];
    row[0] = 0;

    for (j, table) in offers.chunks_exact_mut(stride).enumerate() {
        let mut tail = [0; PERIODS + 1];
        let mut at = stride;

        for t in (1..n).rev() {
            at -= n - t;
            tail[t] = table[at..at + n - t]
                .iter()
                .zip(&tail[t + 1..])
                .map(|(a, &v)| a.difference + v)
                .min()
                .unwrap_or(HIGH);
        }

        let time = model.at(j, 0).time;
        let start = &mut table[..n];

        // If no units are due, omitting a setup also releases its
        // time. Its toll cancels at most an equal extra spare charge.
        let mut best = HIGH;

        for (a, &suffix) in start.iter().zip(&tail[1..]) {
            best = best.min(suffix + if a.load == time { 0 } else { a.difference });
        }
        for (a, &suffix) in start.iter_mut().zip(&tail[1..]) {
            let price = suffix + if a.load == time { 0 } else { a.difference };
            a.credit = (price - best).min(i64::from(u32::MAX)) as u32;
        }

        // All choices add nonnegative loads. Update in reverse
        // order so that no item can be used twice.
        for used in (0..=capacity).rev() {
            let cost = std::mem::replace(&mut row[used], u32::MAX);

            if cost == u32::MAX {
                continue;
            }
            for a in start.iter() {
                let w = if a.load == time { 0 } else { a.load as usize };

                if used + w > capacity {
                    break;
                }
                row[used + w] = row[used + w].min(cost.saturating_add(a.credit));
            }
        }
    }

    row.iter()
        .enumerate()
        .map(|(k, &c)| i64::from(c) + ((capacity - k) as i64) * toll)
        .min()
        .unwrap_or(0)
}

impl Prices {
    pub(super) fn new(model: &Model, prices: &[i64]) -> Option<Self> {
        let n = model.capacity.len();
        let m = model.lots.len() / n;
        let mut toll = [0; PERIODS];
        let mut minimum = [0; PERIODS];
        toll[0] = prices[0];

        for t in 1..n {
            let mut least = HIGH;

            for j in 0..m {
                least = least.min(advance(model, j, t)?);
            }
            minimum[t] = least;
            toll[t] = prices[t].min(least * SCALE);
        }

        // At fixed t, the next setup e ranges from t+1 through n.
        let stride = n * (n + 1) / 2;
        let mut offers = vec![Offer::default(); m * stride];
        let mut base = -model
            .capacity
            .iter()
            .zip(toll)
            .map(|(&k, p)| i64::from(k) * p)
            .sum::<i64>();

        for j in 0..m {
            let mut at = j * stride;

            for (t, &price) in toll.iter().take(n).enumerate() {
                let lot = model.at(j, t);
                let mut load = lot.time;
                let [_, _, fee, unit, _, _] = lot.stage.data;
                let mut cost = i64::from(fee);
                let mut rate = i64::from(unit);

                for e in t + 1..=n {
                    let [d, _, _, _, holding, _] = model.at(j, e - 1).stage.data;
                    load += d;
                    cost += rate * i64::from(d);
                    rate += i64::from(holding);
                    let difference = cost * SCALE + i64::from(load) * price;
                    offers[at] = Offer {
                        difference,
                        load,
                        credit: 0,
                    };

                    at += 1;
                }
            }
        }
        let head = first(model, &mut offers, stride, toll[0]);
        base += head;

        for j in 0..m {
            let mut prefix = [HIGH; PERIODS + 1];
            prefix[0] = 0;

            for t in 0..n {
                if model.at(j, t).stage.data[0] != 0 {
                    break;
                }
                prefix[t + 1] = 0;
            }

            let mut at = j * stride;

            for t in 0..n {
                // Before visiting t, prefix[e] is the cheapest way
                // to cover dates before e using setups before t.
                let prior = prefix[t];

                for skip in &mut prefix[t + 1..=n] {
                    let a = &mut offers[at];
                    let open = prior + a.difference;
                    a.difference = if *skip == HIGH { -HIGH } else { open - *skip };
                    a.credit = a.credit.min(head as u32);
                    *skip = (*skip).min(open) - i64::from(a.credit);
                    at += 1;
                }
            }
            base += prefix[n];
        }

        Some(Self {
            base,
            toll,
            minimum,
            stride,
            offers,
            head,
        })
    }

    pub(super) fn at(&self, j: usize, t: usize, e: usize, n: usize) -> Offer {
        let remaining = n - t;
        let first = (j + 1) * self.stride - remaining * (remaining + 1) / 2;
        self.offers[first + e - t - 1]
    }

    // An overload in period t+1 must move to an earlier setup of
    // the same product. If t is closed for that product, at least
    // two periods of carrying are due. We have already charged the
    // cheapest single period to each displaced unit.
    pub(super) fn additional(
        &self,
        model: &Model,
        t: usize,
        later: &[u8],
        earlier: &[u8],
    ) -> Option<i64> {
        let mut least = HIGH;

        for (j, &date) in later.iter().enumerate() {
            if usize::from(date) != t + 1 {
                continue;
            }

            let mut cost = advance(model, j, t + 1)?;

            if usize::from(earlier[j]) != t {
                if t == 0 {
                    continue;
                }
                cost += advance(model, j, t)?;
            }
            least = least.min(cost);
        }

        (least < HIGH).then(|| (least - self.minimum[t + 1]) * SCALE)
    }
}
