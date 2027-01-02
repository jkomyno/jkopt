//! Bound a calendar by forgetting all incoming backlog and stock
//! constraints. Today each order must still be delivered or pay at
//! least today's penalty. One truck has limited space and the others
//! offer unlimited deliveries at the cheapest regular fee.
//!
//! A customer using a regular stop can move all loads there for free.
//! For any subset using only the limited truck, excess volume must pay
//! at least the lowest penalty per unit of volume in that subset. If
//! the best saving survives this relaxation with full delivery, try
//! to realize it on the actual trucks and check the original rows.

use super::super::CLIENTS;
use super::{Class, Customer, Fleet, NONE, PERIODS, PRODUCTS, Trucks};

#[derive(Default, Copy, Clone)]
struct Quote {
    regular: i64,
    saving: i64,
    relaxed: i64,
    selected: usize,
}

fn volume(c: &Customer, t: usize) -> i64 {
    c.products().iter().map(|p| p.demand[t] * p.weight).sum()
}

fn quote(class: &Class, t: usize, cap: i64, scale: i64) -> Option<Quote> {
    let mut offers = [(0, 0, 0); CLIENTS];
    let mut active = 0;
    let mut price = Quote::default();

    for (j, c) in class.customers.iter().enumerate() {
        let amount = volume(c, t);

        if amount == 0 {
            continue;
        }

        let fee = c.fee[1][t];
        let mut missed = 0;
        let mut rate = i64::MAX;

        for p in c.products().iter().filter(|p| p.demand[t] > 0) {
            let penalty = p.saved[t] - p.saved.get(t + 1).copied().unwrap_or(0);
            missed += penalty * p.demand[t];
            rate = rate.min(penalty * (scale / p.weight));
        }

        // The witness will serve everyone. If skipping a stop
        // could beat its regular fee, leave it to the full search.
        if missed < fee {
            return None;
        }
        price.regular += fee * scale;

        if fee >= c.fee[0][t] {
            offers[j] = (amount, (fee - c.fee[0][t]) * scale, rate);
            active |= 1 << j;
        }
    }

    // Price at most 255 nonempty subsets, independent of capacity.
    let mut packed = 0;
    let mut mask: usize = active;

    while mask != 0 {
        let (mut load, mut gain, mut rate) = (0, 0, i64::MAX);
        let mut bits = mask;

        while bits != 0 {
            let (q, v, r) = offers[bits.trailing_zeros() as usize];
            bits &= bits - 1;
            load += q;
            gain += v;
            rate = rate.min(r);
        }
        if load > cap {
            // Bounded by the scaled cost of missing all these orders.
            price.relaxed = price.relaxed.max(gain - rate * (load - cap));
        } else if (gain, load) > (price.saving, packed) {
            // A tie can free an entire regular truck for the other class.
            packed = load;
            price.saving = gain;
            price.selected = mask;
        }

        mask = (mask - 1) & active;
    }
    Some(price)
}

#[derive(Default, Copy, Clone)]
struct Route {
    selected: usize,
    regular: usize,
}

impl Route {
    fn truck(self, j: usize) -> usize {
        if self.selected & (1 << j) != 0 {
            0
        } else {
            self.regular
        }
    }

    fn fits(self, f: &Fleet, data: &Trucks, class: &Class, t: usize) -> bool {
        let mut space = data.capacity[t][self.regular];

        for (j, c) in class.customers.iter().enumerate() {
            if self.truck(j) == 0 {
                continue;
            }

            let q = volume(c, t);

            if q > 0 {
                space -= q;

                if space < 0 || f.stops[c.stops[t][self.regular] as usize].fee != c.fee[1][t] {
                    return false;
                }
            }
        }
        true
    }
}

fn route(f: &Fleet, d: &Trucks, t: usize) -> Option<(i64, [Route; 2])> {
    let price = |side| quote(&d.classes[side], t, d.capacity[t][0], d.scale);
    let [a, b] = [price(0)?, price(1)?];
    let saving = a.saving.max(b.saving);

    if a.relaxed.max(b.relaxed) > saving {
        return None;
    }
    let bill = a.regular + b.regular - saving;

    for (side, p) in [a, b].into_iter().enumerate() {
        if p.saving != saving {
            continue;
        }

        for first in 1..=2 {
            let mut routes = [
                Route {
                    selected: 0,
                    regular: first,
                },
                Route {
                    selected: 0,
                    regular: 3 - first,
                },
            ];
            routes[side].selected = p.selected;

            // With a single regular truck, the unused second slot has
            // zero capacity. Try assigning the regular to either class.
            if routes
                .iter()
                .zip(&d.classes)
                .all(|(r, c)| r.fits(f, d, c, t))
            {
                return Some((bill, routes));
            }
        }
    }
    None
}

// Write only after every date succeeds. The existing volume table
// expects a zeroed point on fallback.
pub(super) fn schedule(
    f: &Fleet,
    d: &Trucks,
    x: &mut [f64],
    stop: &dyn Fn() -> bool,
) -> Option<i64> {
    let mut stock = [[0; PRODUCTS]; PERIODS];
    let mut used = [0; PRODUCTS];
    let mut routes = [[Route::default(); 2]; PERIODS];
    let mut bill = 0;
    let pools = f.stocks.len() / f.days;

    for t in 0..d.days {
        if stop() {
            return None;
        }

        for c in d.classes.iter().flat_map(|g| &g.customers) {
            for p in c.products() {
                used[p.stock] += p.demand[t];
            }
        }

        for (k, &q) in used[..pools].iter().enumerate() {
            let available = f.stocks[t * pools + k].available - q;

            if available < 0 {
                return None;
            }
            stock[t][k] = available;
        }

        let (cost, ids) = route(f, d, t)?;
        bill += cost;
        routes[t] = ids;
    }

    for t in 0..d.days {
        for (g, r) in d.classes.iter().zip(routes[t]) {
            for (j, c) in g.customers.iter().enumerate() {
                if volume(c, t) == 0 {
                    continue;
                }
                let visit = &f.stops[c.stops[t][r.truck(j)] as usize];

                for (p, &col) in c.products().iter().zip(&visit.columns) {
                    x[col as usize] = (p.demand[t] * d.scale) as f64;
                }
            }
        }
        for (k, &q) in stock[t][..pools].iter().enumerate() {
            let s = &f.stocks[t * pools + k];

            if s.column != NONE {
                x[s.column] = (q * d.scale) as f64;
            }
        }
    }

    Some(bill)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::milp::backlog::{read::orders, tests::vehicles};

    // Enumerate even fractional shipments on one vehicle in integral
    // volume units. The other option is an unrestricted regular visit.
    fn best(customers: &[Customer], room: i64) -> i64 {
        let Some((c, rest)) = customers.split_first() else {
            return 0;
        };
        let [a, b, ..] = c.items;
        let missed = |p: super::super::super::Product, units: i64| {
            (p.demand[0] * p.weight - units) * (p.saved[0] - p.saved[1]) * (6 / p.weight)
        };
        let mut result = (6 * c.fee[1][0]).min(missed(a, 0) + missed(b, 0)) + best(rest, room);

        for x in 0..=room.min(a.weight * a.demand[0]) {
            for y in 0..=(room - x).min(b.weight * b.demand[0]) {
                let bill = 6 * c.fee[0][0] + missed(a, x) + missed(b, y);
                result = result.min(bill + best(rest, room - x - y));
            }
        }
        result
    }

    #[test]
    fn savings_cover_fractional_shipments_and_allow_a_cheaper_delay() {
        let mut tight = 0;
        let mut partial = 0;
        let mut refused = 0;

        for seed in 0..256 {
            let mut class = Class::default();

            for j in 0..3 {
                let mut c = Customer {
                    count: 2,
                    ..Default::default()
                };
                c.fee[0][0] = 1 + (seed * 3 + j) % 6;
                c.fee[1][0] = 4 + (seed + 3 * j) % 7;

                for (i, p) in c.items[..2].iter_mut().enumerate() {
                    let k = 2 * j + i as i64;
                    p.weight = 1 + (k + seed / 7) % 3;
                    p.demand[0] = (4 * k + seed / 3) % 3;
                    p.saved[1] = 99;
                    p.saved[0] = 99 + (seed * 3 + k * 5) % 14;
                }
                class.customers.push(c);
            }

            for cap in [1, 3, 7, 10] {
                let Some(q) = quote(&class, 0, cap, 6) else {
                    refused += 1;
                    continue;
                };

                let cost = best(&class.customers, cap);
                let full = q.regular - q.saving;
                assert!(full >= cost);
                assert!(q.regular - q.relaxed.max(q.saving) <= cost);

                if q.relaxed <= q.saving {
                    assert_eq!(full, cost);
                    tight += 1;
                }

                partial += usize::from(full > cost);
            }
        }
        assert!(
            tight > 100 && partial > 0 && refused > 0,
            "{tight} {partial} {refused}"
        );
    }

    #[test]
    fn either_class_can_need_the_only_regular_truck() {
        let (p, ids, _) = vehicles(5, 37, false, false);
        let o = orders(&p, &ids, false, &|| false).unwrap();
        let mut f = Fleet::read(&p, &o).unwrap();

        for truck in &mut f.vehicles {
            truck.free = 200;
        }

        for stop in &mut f.stops {
            stop.fee = 2;
        }

        for stock in &mut f.stocks {
            stock.available = 50;
        }
        let d = Trucks::read(&f).unwrap();

        let mut x = vec![0.; p.num_vars()];
        // Tied fees can still free the regular carrier.
        assert_eq!(schedule(&f, &d, &mut x, &|| false), Some(40));
        x.fill(0.);

        for side in 0..2 {
            for c in &d.classes[side].customers {
                for day in &c.stops[..d.days] {
                    f.stops[day[0] as usize].fee = 1;
                }
            }
            let d = Trucks::read(&f).unwrap();
            assert!(schedule(&f, &d, &mut x, &|| true).is_none());
            assert!(x.iter().all(|&q| q == 0.));
            assert_eq!(schedule(&f, &d, &mut x, &|| false), Some(30));

            for stop in &mut f.stops {
                stop.fee = 2;
            }

            x.fill(0.);
        }

        f.stocks.last_mut().unwrap().available = 0;

        for stop in &mut f.stops {
            stop.fee = 1;
        }
        let d = Trucks::read(&f).unwrap();
        assert!(schedule(&f, &d, &mut x, &|| false).is_none());
        assert!(x.iter().all(|&q| q == 0.));
    }
}
