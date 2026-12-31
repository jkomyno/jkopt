//! Charge the line a nonnegative toll per unit of capacity, including
//! setup time. Drop the production and storage limits, and subtract the
//! toll on the entire capacity. Each relaxed path now prices independently.
//!
//! For fixed open orders every demand can use the cheapest earlier source,
//! including its cumulative holding charge. The ranking of two sources
//! stays the same on all subsequent dates. With consistent tie breaking,
//! positive orders therefore supply consecutive blocks of demand. Unused
//! orders can be closed. This gives a shortest path even with zero demands
//! and varying production prices.

pub(super) mod columns;

use super::{Lot, Model, PERIODS};

pub(super) const SCALE: i64 = 4096;
const MAX_TOLL: i64 = 65535 * SCALE;

// All arithmetic is integral. Even a plan paying the maximum setup and
// carrying every unit through all 64 periods costs less than 2^52 scaled
// units per product, including tolls. Products share at most 64 capacities.
// Use i128 just for the cross products of cost and quantity differences.
#[derive(Clone, Copy, Default)]
struct Line {
    cost: i64,
    load: i64,
}

impl Line {
    fn at(self, toll: i64) -> i64 {
        self.cost + self.load * toll
    }
}

// One order at t covers [t, u). An empty block can be skipped for free.
fn orders(path: &[Lot], t: usize, mut visit: impl FnMut(usize, Line)) {
    let source = &path[t];
    let [_, _, fee, unit, _, _] = source.stage.data;
    let mut delivered = i64::from(unit);
    let mut quantity = 0;
    let mut cost = 0;

    for (i, step) in path.iter().enumerate().skip(t) {
        let [d, _, _, _, hold, _] = step.stage.data;
        quantity += i64::from(d);
        cost += delivered * i64::from(d);
        delivered += i64::from(hold);
        let line = if quantity > 0 {
            Line {
                cost: (cost + i64::from(fee)) * SCALE,
                load: quantity + i64::from(source.time),
            }
        } else {
            Line::default()
        };
        visit(i + 1, line);
    }
}

// Loads arrive in increasing order. Discard lines that cannot minimize
// cost at any nonnegative toll.
fn insert(hull: &mut [Line], mut len: usize, line: Line) -> usize {
    if len > 0 && hull[len - 1].cost <= line.cost {
        return len;
    }
    if len > 0 && hull[len - 1].load == line.load {
        len -= 1;
    }
    while len >= 2 {
        let a = hull[len - 2];
        let b = hull[len - 1];

        if i128::from(a.cost - b.cost) * i128::from(line.load - b.load)
            > i128::from(b.cost - line.cost) * i128::from(b.load - a.load)
        {
            break;
        }

        len -= 1;
    }
    hull[len] = line;
    len + 1
}

// On the integer toll grid a crossing at v/w removes w units of slope.
// Split that drop between floor(v/w) and its successor so every finite
// difference of the envelope stays exact.
// Each load difference fits the sum of one product demand and
// one setup time. A crossing beyond the maximum toll can move
// to that endpoint without changing any step inside the grid.
fn drops(hull: &[Line], mut record: impl FnMut((u32, u32))) {
    for pair in hull.windows(2) {
        let v = pair[0].cost - pair[1].cost;
        let w = pair[1].load - pair[0].load;
        let whole = v / w;
        let rest = v % w;

        if whole > 0 {
            record((whole.min(MAX_TOLL) as u32, (w - rest) as u32));
        }

        if rest > 0 {
            record(((whole + 1).min(MAX_TOLL) as u32, rest as u32));
        }
    }
}

fn choose(changes: &mut [(u32, u32)], mut room: i64, center: bool) -> i64 {
    if room < 0 {
        return MAX_TOLL;
    }

    if room == 0 {
        // Already full at minimum load. Any toll above the last
        // change gives this same load without sorting the changes.
        let first = changes.iter().map(|x| x.0).max().unwrap_or(0);
        return (i64::from(first) + i64::from(center)).min(MAX_TOLL);
    }

    changes.sort_unstable_by_key(|&(toll, _)| std::cmp::Reverse(toll));

    // If demand exactly fills the line across a price interval,
    // a breakpoint can make all tied products change at once.
    // The midpoint preserves the bound and avoids those ties.
    let mut high = None;
    let middle = |low: i64, high: Option<i64>| match high {
        Some(hi) => low + (hi - low) / 2,
        None => low,
    };

    for &(toll, weight) in changes.iter() {
        room -= i64::from(weight);

        if room < 0 {
            return middle(i64::from(toll), high);
        }
        if center && room == 0 {
            high = Some(i64::from(toll));
        }
    }
    middle(0, high)
}

// Fixed switches leave a network with integral data and charges.
pub(super) fn rounded(value: i64) -> i64 {
    (value + SCALE - 1).max(0) / SCALE
}

struct Sweep<'a> {
    rows: &'a mut [i64],
    changes: Vec<(u32, u32)>,
}

impl Sweep<'_> {
    // Relative to the shortest prefix, an order [t, end) costs
    // left[t] + price - left[end] extra. These nonnegative differences
    // telescope over a plan. At the rounded bound their sum plus any
    // tolls on unused capacity must fit in the rounding allowance.
    // Spend that allowance greedily, reserving line capacity as we go.
    // Failure discards just this proposal.
    fn recover(
        &self,
        model: &Model,
        tolls: &[i64],
        target: i64,
        mut budget: i64,
        x: &mut [f64],
    ) -> bool {
        let n = tolls.len();
        let mut room = [0; PERIODS];
        room[..n].copy_from_slice(&model.capacity);

        let mut amounts = [0; PERIODS * super::PRODUCTS];

        for (j, path) in model.lots.chunks_exact(n).enumerate() {
            let left = &self.rows[j * (n + 1)..][..=n];
            let mut end = n;
            let mut qty = 0;
            let mut carrying = 0;

            for t in (0..n).rev() {
                let [d, limit, fee, unit, hold, stock] = path[t].stage.data;

                if qty > stock {
                    return false;
                }
                carrying += i64::from(hold) * i64::from(qty);
                qty += d;

                if qty == 0 {
                    end = t;
                    continue;
                }
                let load = qty + path[t].time;

                if load > room[t] || qty > limit {
                    continue;
                }
                let cost = carrying + i64::from(fee) + i64::from(unit) * i64::from(qty);
                let price = cost * SCALE + i64::from(load) * tolls[t];
                let extra = left[t] + price - left[end];
                debug_assert!(extra >= 0);

                if extra <= budget {
                    budget -= extra;
                    room[t] -= load;
                    amounts[j * n + t] = qty;
                    end = t;
                    qty = 0;
                    carrying = 0;
                }
            }

            if end != 0 {
                return false;
            }
        }

        model
            .accept(&amounts[..model.lots.len()], target..=target, x)
            .is_some()
    }

    // At period t all starts before t already have their new tolls. A
    // path using t ends that order at u. A path skipping t crosses the
    // date on a previous order ending at some u > t. Both can therefore
    // reuse the old suffix distances from u onward.
    fn update(&mut self, model: &Model, tolls: &mut [i64], center: bool, quarters: i64) -> i64 {
        let n = tolls.len();

        let half = self.rows.len() / 2;
        let (lefts, rights) = self.rows.split_at_mut(half);
        lefts.fill(i64::MAX);

        for (j, path) in model.lots.chunks_exact(n).enumerate() {
            let at = j * (n + 1);
            let right = &mut rights[at..=at + n];
            lefts[at] = 0;

            if n > 24 {
                columns::suffixes(path, tolls, SCALE, |t, c| right[t] = c);
                continue;
            }

            for t in (1..n).rev() {
                let mut best = i64::MAX;
                orders(path, t, |u, line| {
                    best = best.min(line.at(tolls[t]) + right[u]);
                });
                right[t] = best;
            }
        }

        let mut total = 0;
        // Only the active prefix participates in each minimum.
        let mut hull = [Line::default(); PERIODS + 1];
        // Most coordinates have few changes. Keep the initial eight
        // per product locally and reuse the spill across coordinates.
        let mut storage = [(0, 0); 8 * super::PRODUCTS];
        let local = &mut storage[..8 * (model.lots.len() / n)];

        for (t, toll) in tolls.iter_mut().enumerate() {
            self.changes.clear();

            let mut count = 0;

            let mut room = i64::from(model.capacity[t]);

            for (j, path) in model.lots.chunks_exact(n).enumerate() {
                let at = j * (n + 1);
                let left = &lefts[at..=at + n];
                let right = &rights[at..=at + n];
                let mut len = 0;

                if t > 0 {
                    hull[0].load = 0;
                    hull[0].cost = (t + 1..=n).map(|u| left[u] + right[u]).min().unwrap();
                    len = 1;
                }

                orders(path, t, |u, mut line| {
                    line.cost += left[t] + right[u];
                    len = insert(&mut hull, len, line);
                });
                room -= hull[0].load;
                drops(&hull[..len], |change| {
                    if count < local.len() {
                        local[count] = change;
                        count += 1;
                    } else {
                        if self.changes.is_empty() {
                            self.changes.extend_from_slice(local);
                        }
                        self.changes.push(change);
                    }
                });
            }

            // Raising one toll can merely displace an order to the
            // next date. Try crossing the current tie before pricing
            // the next date. The new toll remains nonnegative and
            // all path prices below use the actual value selected.
            let changes = if self.changes.is_empty() {
                &mut local[..count]
            } else {
                &mut self.changes
            };

            let next = choose(changes, room, center);
            *toll = (next + quarters * (next - *toll).max(0) / 4).min(MAX_TOLL);
            total -= *toll * i64::from(model.capacity[t]);

            for (j, path) in model.lots.chunks_exact(n).enumerate() {
                let at = j * (n + 1);
                let left = &mut lefts[at..=at + n];
                orders(path, t, |u, line| {
                    left[u] = left[u].min(left[t] + line.at(*toll));
                });
            }
        }

        // Only distances recomputed at the selected tolls enter the bound.
        total + lefts.chunks_exact(n + 1).map(|row| row[n]).sum::<i64>()
    }
}

pub(super) fn lower(
    model: &Model,
    tolls: &mut [i64],
    x: &mut [f64],
    stop: &impl Fn() -> bool,
) -> (i64, bool) {
    let n = model.capacity.len();
    let m = model.lots.len() / n;
    // Keep at most 4 KiB of forward and backward distances locally.
    let size = 2 * m * (n + 1);
    let mut heap;
    let rows = if size <= 512 {
        &mut [0; 512][..size]
    } else {
        heap = vec![0; size];
        heap.as_mut_slice()
    };

    let mut pass = Sweep {
        rows,
        changes: Vec::new(),
    };

    let mut best = 0;
    let mut peak = [0; PERIODS];
    let peak = &mut peak[..n];
    let mut tried = false;

    // Extra sweeps can resolve price ties across several dates. Limit
    // the work by the number of possible order arcs on all paths.
    let arcs = model.lots.len() * (n + 1) / 2;
    let rounds = ((1 << 14) / arcs).clamp(4, 16);

    // When the interior solution still ties, take the smallest
    // maximizing prices. Keeping scarce capacity cheap can expose
    // another support and give the stock search cheaper alternatives.
    // When inventory tables would be clipped, try raising scarce
    // prices an extra half, three quarters and one and a half
    // times the coordinate step. Allow a short run of declines
    // before restarting. Finish with ordinary coordinate sweeps
    // so the remaining searches keep their usual starting prices.
    let accelerate = super::repair::clipped(model);

    for (extra, center, count) in [
        (2, true, rounds),
        (3, true, rounds),
        (6, true, rounds),
        (0, true, rounds),
        (0, false, 4),
    ] {
        if extra > 0 && !accelerate {
            continue;
        }

        let mut stale = 0;

        tolls.fill(0);

        let mut previous = 0;

        for round in 0..count {
            if stop() {
                break;
            }

            let value = pass.update(model, tolls, center, extra);
            // Prefer a shortest path before spending the allowance
            // on an alternative that could displace another product.
            let target = rounded(value);
            let budget = target * SCALE - value;

            if pass.recover(model, tolls, target, 0, x)
                || (budget > 0 && pass.recover(model, tolls, target, budget, x))
            {
                return (target, true);
            }

            if value > best {
                best = value;
                peak.copy_from_slice(tolls);
            }
            // A stalled coordinate sweep can move the same load back
            // and forth. Try changing all prices before restarting.
            if !tried && extra > 0 && (round + 1 == count.min(6) || value <= previous) {
                tried = true;

                if columns::support(model, peak, &mut best, x, stop) {
                    return (rounded(best), true);
                }
            }

            if value <= previous {
                stale += 1;

                if extra == 0 || stale >= 3 {
                    break;
                }
            } else {
                stale = 0;
            }
            previous = value;
        }
    }
    (rounded(best), false)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn many_distinct_changes_spill_without_losing_a_crossing() {
        // Each later date has a cheaper unit price than the one before.
        // Price the free first date so exactly four units per product
        // use it. Every possible block end gives a separate crossing.
        for n in [16, 32, PERIODS] {
            let mut limits = vec![2; n];
            limits[0] = 8;
            let model = super::super::tests::line(limits, 2, |_, t| {
                let unit = if t == 0 { 0 } else { (n - t) as u32 };
                ([1, n as u32, 0, unit, 0, n as u32], 0)
            });

            let mut pass = Sweep {
                rows: &mut vec![0; 4 * (n + 1)],
                changes: Vec::new(),
            };

            for _ in 0..2 {
                let mut tolls = vec![0; n];
                let price = pass.update(&model, &mut tolls, true, 0);
                assert_eq!(tolls[0], (n as i64 - 4) * SCALE + SCALE / 2);
                assert_eq!(price, ((n - 4) * (n - 3)) as i64 * SCALE);
                let mut x = vec![-1.; 6 * n];
                assert!(pass.recover(&model, &tolls, price / SCALE, 0, &mut x));
                assert_eq!(super::super::tests::value(&model, &x), price / SCALE);
            }
        }
    }

    #[test]
    fn bounded_crossings_match_every_integer_price_in_the_active_range() {
        let mut draw = crate::pdlp::milp::random_index(481533);

        for case in 0..512 {
            let mut hull = [Line::default(); 12];
            let mut len = 0;
            let mut lines = [Line::default(); 12];

            for (i, line) in lines.iter_mut().enumerate() {
                line.load = (i / 2) as i64;
                line.cost = draw(100) as i64;
                len = insert(&mut hull, len, *line);
            }

            let mut changes = Vec::new();
            drops(&hull[..len], |x| changes.push(x));

            for room in 0..=6 {
                // All intercepts are below 100 and distinct slopes
                // differ by at least one, so prices above 100 cannot
                // improve on the best value in this range.
                let value = |p| lines.iter().map(|l| l.at(p)).min().unwrap() - room * p;
                let best = (0..=100).map(value).max().unwrap();

                for center in [false, true] {
                    let p = choose(&mut changes, room, center);
                    assert_eq!(value(p), best, "case {case}, room {room}");
                }
            }
        }

        let mut changes = Vec::new();
        drops(
            &[
                Line {
                    cost: 1 << 40,
                    load: 0,
                },
                Line { cost: 0, load: 1 },
            ],
            |x| changes.push(x),
        );
        assert_eq!(choose(&mut changes, 0, true), MAX_TOLL);
        assert_eq!(choose(&mut changes, 0, false), MAX_TOLL);
    }
}
