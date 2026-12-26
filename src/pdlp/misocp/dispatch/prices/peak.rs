//! Cover both the first load and one later peak. Each offer carries
//! upper bounds on available output and a lower bound on reduced cost.

use super::{Fleet, Mode, Unit, Work};

#[derive(Clone, Copy, Default)]
struct Offer {
    first: f64,
    peak: f64,
    cost: f64,
}

impl Offer {
    fn dominates(self, other: Self) -> bool {
        self.first >= other.first && self.peak >= other.peak && self.cost <= other.cost
    }

    fn add(self, other: Self) -> Self {
        Self {
            first: (self.first + other.first).next_up(),
            peak: (self.peak + other.peak).next_up(),
            cost: (self.cost + other.cost).next_down(),
        }
    }
}

impl Unit {
    // Each run and its continuation occupy disjoint periods. At most
    // one of them supplies the peak.
    fn offers(&self, prices: &[f64], peak: usize) -> Option<Vec<Offer>> {
        let h = prices.len();
        let mut cost = self.interval_cost(prices, Mode::Bound);

        let mut suffix = vec![vec![Offer::default()]; h + 1];

        for (start, ends, initial) in self.runs() {
            let mut list = if initial {
                Vec::new()
            } else {
                suffix[start + 1].clone()
            };

            for end in ends {
                let value = cost(start, end, initial, f64::INFINITY);

                if value == f64::INFINITY {
                    continue;
                }
                if !value.is_finite() {
                    return None;
                }

                let mut cap = 0.;

                if (start..end).contains(&peak) {
                    let mut hi = self.range.min(self.forward(start, peak, initial));

                    if end < h {
                        hi = hi.min((self.fall * (end - 1 - peak) as f64).next_up());
                    }

                    cap = (self.low + hi).next_up();
                }

                for tail in &suffix[h.min(end + self.down)] {
                    let offer = Offer {
                        first: if start == 0 {
                            self.initial_capacity(end)
                        } else {
                            0.
                        },
                        peak: cap.max(tail.peak),
                        cost: (value + tail.cost).next_down(),
                    };

                    if !list.iter().any(|a| a.dominates(offer)) {
                        list.retain(|a| !offer.dominates(*a));
                        list.push(offer);
                    }
                }
            }

            suffix[start] = list;
        }

        Some(suffix.swap_remove(if self.initial { 0 } else { self.hold }))
    }
}

// Sort by decreasing first capacity. A previous state dominates the
// current one exactly when it also covers its peak at no higher cost.
// Keep only the decreasing cost breakpoints of this second test.
fn prune(states: &mut Vec<Offer>) {
    states.sort_unstable_by(|a, b| {
        b.first
            .total_cmp(&a.first)
            .then(b.peak.total_cmp(&a.peak))
            .then(a.cost.total_cmp(&b.cost))
    });
    let mut curve = Vec::<(f64, f64)>::new();

    states.retain(|v| {
        let k = curve.partition_point(|(q, _)| *q >= v.peak);

        if k > 0 && curve[k - 1].1 <= v.cost {
            return false;
        }

        let end = k + curve[k..].partition_point(|(_, c)| *c >= v.cost);
        curve.splice(k..end, [(v.peak, v.cost)]);
        true
    });
}

impl Fleet {
    pub(in super::super) fn peak_bound(
        &self,
        prices: &[f64],
        startup_price: f64,
        target: f64,
        work: &mut Work<'_>,
    ) -> Option<f64> {
        let marginal = self
            .units
            .iter()
            .map(|g| (g.linear + g.square) / g.range)
            .fold(0., f64::max);

        let mut order: Vec<_> = (1..prices.len())
            .filter(|&t| prices[t] > marginal)
            .collect();
        order.sort_unstable_by(|&a, &b| prices[b].total_cmp(&prices[a]));

        let mut best = f64::NEG_INFINITY;

        // A high price can pay for discrete starts. Require capacity
        // explicitly at each of the two largest such premiums in turn.
        for t in order.into_iter().take(2) {
            if !work.take() {
                break;
            }

            let mut trial = prices.to_vec();
            trial[t] = marginal;
            let premiums = [(startup_price - prices[0]).max(0.), prices[t] - marginal];

            if let Some(lower) = self.cover_peak(&trial, t, premiums, target, work) {
                best = best.max(lower);
            }
        }
        best.is_finite().then_some(best)
    }

    pub(super) fn cover_peak(
        &self,
        prices: &[f64],
        t: usize,
        [first_price, peak_price]: [f64; 2],
        target: f64,
        work: &Work<'_>,
    ) -> Option<f64> {
        if !target.is_finite() {
            return None;
        }

        let mut first = self.demand[0];
        let mut peak = self.demand[t];
        let mut units = Vec::with_capacity(self.units.len());

        // Remove the capacity common to every offer. Once the remaining
        // demand is covered, extra capacity cannot improve a continuation.
        for unit in &self.units {
            if (work.stop)() {
                return None;
            }

            let mut offers = unit.offers(prices, t)?;
            let a = offers.iter().map(|o| o.first).reduce(f64::min)?;
            let b = offers.iter().map(|o| o.peak).reduce(f64::min)?;
            first = (first - a).next_down().max(0.);
            peak = (peak - b).next_down().max(0.);

            for offer in &mut offers {
                offer.first = (offer.first - a).next_up();
                offer.peak = (offer.peak - b).next_up();
            }

            units.push(offers);
        }

        // Combine the units that vary in one period together to keep
        // the two-dimensional frontier small.
        units.sort_by_key(|list| {
            let same_first = list.iter().all(|o| o.first == list[0].first);
            let varies_peak = list.iter().any(|o| o.peak != list[0].peak);

            (same_first, varies_peak, list.len())
        });

        let mut remaining = vec![Offer::default(); units.len() + 1];

        // Discount the unassigned capacity at nonnegative prices. Adding
        // back the price of still uncovered load gives a lower bound on
        // every completion, even if its generators run below capacity.
        for (i, list) in units.iter().enumerate().rev() {
            let mut tail = Offer {
                cost: f64::INFINITY,
                ..Offer::default()
            };

            for o in list {
                tail.first = tail.first.max(o.first);
                tail.peak = tail.peak.max(o.peak);
                let cost = (-first_price).mul_add(o.first, o.cost).next_down();
                tail.cost = tail
                    .cost
                    .min((-peak_price).mul_add(o.peak, cost).next_down());
            }

            remaining[i] = tail.add(remaining[i + 1]);
        }

        let cost = self
            .demand
            .iter()
            .zip(prices)
            .fold(0., |s, (d, p)| d.mul_add(*p, s).next_down());

        let mut states = vec![Offer {
            cost,
            ..Offer::default()
        }];

        let mut next = Vec::new();

        for (i, list) in units.iter().enumerate() {
            if (work.stop)() || states.len() * list.len() > 65536 {
                return None;
            }

            next.clear();

            let rest = remaining[i + 1];

            for old in &states {
                for offer in list {
                    let mut state = old.add(*offer);
                    state.first = state.first.min(first);
                    state.peak = state.peak.min(peak);
                    let a = (first - state.first).next_down();
                    let b = (peak - state.peak).next_down();

                    if a > rest.first || b > rest.peak {
                        continue;
                    }
                    let floor = first_price.mul_add(a, rest.cost).next_down();
                    let floor = peak_price.mul_add(b, floor).next_down();

                    let lower = (state.cost + floor).next_down();

                    if !lower.is_finite() {
                        return None;
                    }

                    if lower < target {
                        next.push(state);
                    }
                }
            }
            if next.is_empty() {
                return Some(target);
            }
            prune(&mut next);
            std::mem::swap(&mut states, &mut next);
        }

        // All discarded continuations cost at least the target. The
        // proof can raise the bound only as far as that cutoff.
        Some(states.iter().map(|o| o.cost).fold(target, f64::min))
    }
}
