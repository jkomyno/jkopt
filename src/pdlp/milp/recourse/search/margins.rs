//! Price tariffs on partial supports. The first demands determine
//! the response volumes. A suffix interval bounds the contribution
//! of the remaining demands. Update only the new anchor loads while
//! descending the tree and reuse the table when backtracking.

use super::super::SPLITS;
use super::{Kink, Model, Plan, Prices, Region, SCALE};

pub(super) struct Margins<'a> {
    pub(super) terms: Vec<Margin<'a>>,
    // One row per depth, one column per original price. Sorting
    // prices leaves these indices unchanged.
    rows: Vec<Load>,
    width: usize,
}

#[derive(Clone, Copy, Default)]
struct Load {
    assigned: i64,
    suffix: (i64, i64),
}

pub(super) struct Margin<'a> {
    kink: &'a Kink,
    slope: &'a [i64],
    triggers: &'a [i64],
    rates: (i64, i64),
    slot: usize,
}

impl Model {
    pub(super) fn margins<'a>(&'a self, prices: &'a Prices) -> Margins<'a> {
        let mut margins = Vec::with_capacity(prices.kinks.len());

        for r in &self.responses {
            for &idx in &r.charges {
                let kink = &prices.kinks[idx];
                let slope = prices.slope(idx);
                let triggers = &r.takes;
                let it = r.branches.iter().map(|&j| slope[j]);
                let rates = (it.clone().min().unwrap(), it.max().unwrap());
                let slot = margins.len();

                margins.push(Margin {
                    kink,
                    slope,
                    slot,
                    triggers,
                    rates,
                });
            }
        }

        let width = margins.len();
        let count = width * (self.demands.len() - self.feeding + 1);

        Margins {
            terms: margins,
            rows: vec![Load::default(); count],
            width,
        }
    }

    // Only the increment over the cheapest open route needs to be
    // paid for each shift. Relax their shared allowance separately.
    pub(super) fn penalty(
        &self,
        prices: &Prices,
        plan: &Plan,
        end: usize,
        table: &mut Margins<'_>,
        cut: i64,
    ) -> i64 {
        let Margins {
            terms: margins,
            rows,
            width,
        } = table;
        let width = *width;
        let mut score = plan.excess;
        let mut amount = [0; SPLITS];

        for (j, s) in plan.shifts[..plan.len].iter().enumerate() {
            let rate = prices.unit[s.route()] - prices.unit[plan.anchor(s.group())];
            let cap = self.demands[s.group()].amount;
            amount[j] = if rate == 0 {
                cap
            } else {
                cap.min(((cut - plan.excess).max(0) + rate - 1) / rate)
            };
        }

        for m in margins.iter() {
            let a = m.slope;
            // A pruned prefix can stop early. Every surviving
            // prefix writes a full row before any child reads it.
            let slot = (end - self.feeding) * width + m.slot;
            let assigned = rows[slot - width].assigned
                + self.demands[end - 1].amount * a[plan.anchor(end - 1)];
            rows[slot].assigned = assigned;
            let (mut lo, mut hi) = rows[slot].suffix;

            for (j, s) in plan.shifts[..plan.len].iter().enumerate() {
                let delta = amount[j] * (a[s.route()] - a[plan.anchor(s.group())]);
                lo += delta.min(0);
                hi += delta.max(0);
            }
            lo += assigned;
            hi += assigned;
            score += m.kink.residual(lo, hi);

            if score >= cut {
                break;
            }
        }

        score
    }

    // Price one selected support at the smallest and largest response
    // rates. A shift changes both the direct and the induced load.
    pub(super) fn restricted(&self, head: &Plan, m: &Margin<'_>, range: &Region) -> (i64, i64) {
        let low = |j: usize| m.slope[j] + m.triggers[j] * m.rates.0;
        let high = |j: usize| m.slope[j] + m.triggers[j] * m.rates.1;
        let mut l = 0;
        let mut h = 0;

        for (i, d) in self.demands[..self.feeding].iter().enumerate() {
            l += d.amount * low(head.anchor(i));
            h += d.amount * high(head.anchor(i));
        }
        let mut l = i128::from(l) * i128::from(SCALE);
        let mut h = i128::from(h) * i128::from(SCALE);

        for (i, s) in head.shifts[..head.len].iter().enumerate() {
            let a = head.anchor(s.group());
            let x = low(s.route()) - low(a);
            let y = high(s.route()) - high(a);
            l += x as i128 * if x > 0 { range.lo[i] } else { range.hi[i] } as i128;
            h += y as i128 * if y > 0 { range.hi[i] } else { range.lo[i] } as i128;
        }

        let shift = SCALE.trailing_zeros();
        let l = (l >> shift) as i64;
        let h = -((-h >> shift) as i64);
        (l, h.max(l))
    }

    pub(super) fn envelope(
        &self,
        tail: &Plan,
        head: &Plan,
        range: &Region,
        table: &Margins<'_>,
        cut: i64,
        limits: &[(i64, i64)],
    ) -> bool {
        let Margins {
            terms: margins,
            rows,
            width,
        } = table;
        let width = *width;
        let mut value = tail.excess;
        let start = (self.demands.len() - self.feeding) * width;

        for (i, m) in margins.iter().enumerate() {
            let a = m.slope;
            let (mut l, mut h) = if let Some(&v) = limits.get(i) {
                v
            } else {
                self.restricted(head, m, range)
            };

            let assigned = rows[start + m.slot].assigned;

            for s in &tail.shifts[..tail.len] {
                let diff =
                    self.demands[s.group()].amount * (a[s.route()] - a[tail.anchor(s.group())]);
                l += diff.min(0);
                h += diff.max(0);
            }
            value += m.kink.residual(l + assigned, h + assigned);

            if value >= cut {
                return true;
            }
        }
        false
    }
}

impl Model {
    // The full-load price determines which routes may be anchors.
    // Other routes can only be shifts. Even using the most expensive
    // affordable anchor, a strictly dearer shift has to pay its fee
    // and marginal premium out of the remaining allowance.
    fn affordable(&self, prices: &Prices, table: &mut Margins<'_>, limit: i64) {
        let Margins {
            terms: margins,
            rows,
            width,
        } = table;
        let width = *width;

        for i in (self.feeding..self.demands.len()).rev() {
            let d = &self.demands[i];
            let cheap = |j: usize| prices.excess[j] < limit;
            let unit = d
                .routes
                .iter()
                .filter(|&&j| cheap(j))
                .map(|&j| prices.unit[j])
                .max()
                .unwrap_or(0);

            let mut active = [0i64; super::super::MAX_ROUTES];

            for &j in &d.routes {
                let free = limit - prices.fee[j];

                if free > 0 && !cheap(j) {
                    let delta = prices.unit[j] - unit;
                    active[j] = if delta <= 0 {
                        d.amount
                    } else {
                        d.amount.min((free + delta - 1) / delta)
                    };
                }
            }

            for m in margins.iter() {
                let a = m.slope;
                let mut low = i64::MAX;
                let mut high = i64::MIN;

                for &j in &d.routes {
                    if cheap(j) {
                        low = low.min(a[j]);
                        high = high.max(a[j]);
                    }
                }
                // A positive allowance always admits a zero-excess anchor.
                debug_assert!(low < i64::MAX);
                let mut l = d.amount * low;
                let mut h = d.amount * high;
                let mut x = low;
                let mut y = high;

                for &j in &d.routes {
                    if active[j] != 0 {
                        l = l.saturating_sub(active[j] * (low - a[j]).max(0));
                        h = h.saturating_add(active[j] * (a[j] - high).max(0));
                        x = x.min(a[j]);
                        y = y.max(a[j]);
                    }
                }

                let slot = (i - self.feeding) * width + m.slot;
                let next = rows[slot + width].suffix;
                rows[slot].suffix = (next.0 + l.max(d.amount * x), next.1 + h.min(d.amount * y));
            }
        }
    }
}

impl Model {
    // Rebuild every endpoint from the supplied supports. Never carry
    // the initial guess or its price limit into the proof.
    pub(super) fn ranges(
        &self,
        prices: &Prices,
        table: &mut Margins<'_>,
        heads: &[(i64, Plan, Region)],
        limit: i64,
        proof: bool,
    ) {
        debug_assert!(limit > 0 && !heads.is_empty());
        let end = self.demands.len();

        for m in &table.terms {
            let mut range = (i64::MAX, i64::MIN);

            for (_, head, region) in heads {
                let (l, h) = self.restricted(head, m, region);
                range = (range.0.min(l), range.1.max(h));
            }
            table.rows[(end - self.feeding) * table.width + m.slot].suffix = range;
        }
        self.affordable(prices, table, limit);

        if proof {
            table.terms.retain(|m| {
                let (l, h) = table.rows[m.slot].suffix;
                m.kink.residual(l, l) > 0 || m.kink.residual(h, h) > 0
            });

            if heads.len() > 1 && table.terms.len() > 8 {
                // Probe interior loads only to decide which price
                // to check first. Pruning always uses the full range.
                table.terms.sort_unstable_by_key(|m| {
                    let (l, h) = table.rows[m.slot].suffix;
                    let l = i128::from(l);
                    let h = i128::from(h);
                    let sample = [(3 * l + h) / 4, (h + l) / 2, (3 * h + l) / 4];

                    std::cmp::Reverse(
                        sample
                            .map(|v| m.kink.residual(v as i64, v as i64).min(limit))
                            .into_iter()
                            .sum::<i64>(),
                    )
                });
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::tests::instance;
    use super::*;

    #[test]
    fn rebuild_the_prefix_bounds_when_switching_from_seed_to_proof() {
        let p = instance(6., 1., true);
        let model = Model::read(&p, &[6, 7, 8, 9, 10, 11]).unwrap();
        let prices = model.prices(&p, Some(&[0.25])).unwrap();
        let mut table = model.margins(&prices);
        assert_eq!(table.width, 1);
        let step = prices.slope(0)[2];
        let paid = prices.excess[3];
        let mut head = Plan::default();
        head.anchor[0] = 1;
        let range = Region::default();
        let mut tail = Plan::default();
        tail.anchor[1] = 2;
        // Buying route 3 and moving the entire demand onto it
        // exactly reaches the strict cutoff. As a secondary route it
        // can still move a fraction, rounded up to one unit here.
        model.ranges(&prices, &mut table, &[(0, head, range)], paid, false);
        assert_eq!(table.rows[0].suffix, (step, 2 * step));
        model.penalty(&prices, &tail, 2, &mut table, paid);
        assert_eq!(table.rows[1].assigned, 2 * step);
        head.anchor[0] = 0;
        // Six units now trigger a response. The second demand may
        // move either way. No previous anchor or cutoff should remain.
        model.ranges(&prices, &mut table, &[(0, head, range)], paid + 1, true);
        assert_eq!(table.rows[0].suffix, (6 * step, 14 * step));
        tail.anchor[1] = 3;
        tail.excess = paid;
        assert!(model.penalty(&prices, &tail, 2, &mut table, paid + 1) >= paid);
        assert_eq!(table.rows[1].assigned, 0);
    }
}
