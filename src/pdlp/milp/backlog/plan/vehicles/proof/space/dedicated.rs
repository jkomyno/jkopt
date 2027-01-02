//! Eliminate two nonbinding vehicle capacities on each date.
//!
//! If each class can take a different truck that could carry its
//! entire demand, use those two as dedicated trucks. A class must
//! prefer its assigned truck at every customer over the other one.
//! Moving all its stops there cannot add fees. Stock is sufficient
//! at every date, so a paid visit may also clear all pending orders.
//! The possible third truck is the only one shared across classes.

use super::{Customer, Fleet, Layout, Trucks};
use crate::pdlp::milp::integral::gcd;

pub(super) fn reserve(f: &Fleet, data: &Trucks, layouts: [&Layout; 2]) -> Option<[Layout; 2]> {
    if layouts.iter().any(|l| !l.pools.is_power_of_two()) || data.independent(f) {
        return None;
    }

    let mut assigned = [0_u32; 2];
    let mut due = [0; 2];
    let mut first = 0;

    for t in 0..data.days {
        let end = first + data.regular[t] as usize + 1;

        for (i, c) in data.classes.iter().enumerate() {
            for product in c.customers.iter().flat_map(Customer::products) {
                due[i] += layouts[i].ticks(product.demand[t]);
            }
        }

        // Each effective capacity is already clipped by stock. This
        // also checks the cumulative inventory against all orders due.
        let fits = |class: usize, i: usize, j: usize| {
            let slot = layouts[class].slots[i];
            slot.capacity as i64 >= due[class]
                && data.classes[class].customers.iter().all(|c| {
                    let charge = |id| f.stops[c.stops[t][id] as usize].fee;
                    charge(i - first) <= charge(j - first)
                })
        };

        let (a, b) = (first..end)
            .flat_map(|i| (first..end).map(move |j| (i, j)))
            .filter(|&(i, j)| i != j && fits(0, i, j) && fits(1, j, i))
            .max_by_key(|&(i, j)| data.capacity[t][i - first] + data.capacity[t][j - first])?;
        assigned[0] |= 1 << a;
        assigned[1] |= 1 << b;
        first = end;
    }

    let prepare = |i: usize| {
        let mut layout = layouts[i].clone();
        layout.dedicated = assigned[i];

        for (j, slot) in layout.slots[..layout.n].iter_mut().enumerate() {
            if (assigned[0] | assigned[1]) & (1 << j) != 0 {
                slot.capacity = 0;
            }
        }
        layout.reduce_units();
        layout.single_stops(f, &data.classes[i].customers);
        layout.index()?;
        Some(layout)
    };

    Some([prepare(0)?, prepare(1)?])
}

impl Layout {
    // A stop must save strictly more than its fee. If the two
    // smallest profitable quantities cannot fit together, record
    // only occupancy. With one product per customer the winner can
    // take as much as possible and displace any later deliveries.
    fn single_stops(&mut self, f: &Fleet, customers: &[Customer]) {
        if customers.iter().any(|c| c.count != 1) {
            return;
        }
        for s in &mut self.slots[..self.n] {
            if s.capacity < 2 {
                continue;
            }
            let cap = s.capacity as i64;
            let mut first = cap + 1;
            let mut second = cap + 1;

            for c in customers {
                let saving = c.items[0].saved[s.day] * self.step;

                if saving == 0 {
                    continue;
                }

                let fee = f.stops[c.stops[s.day][s.id] as usize].fee * self.units;
                let need = fee / saving + 1;
                second = second.min(first.max(need));
                first = first.min(need);
            }
            if first > cap {
                s.capacity = 0;
            } else if first + second > cap {
                s.single = s.capacity;
                s.capacity = 1;
            }
        }
    }

    // All demand and stock counts are multiples of units. If the
    // remaining truck capacities share a divisor with them, the
    // integral flow argument applies on that coarser scale too.
    fn reduce_units(&mut self) {
        let slots = &mut self.slots[..self.n];
        let divisor = slots
            .iter()
            .fold(self.units, |d, s| gcd(d, s.capacity as i64));

        if divisor > 1 {
            self.units /= divisor;
            self.volume *= divisor;

            for x in &mut self.stock {
                *x /= divisor;
            }

            for s in slots {
                s.capacity /= divisor as usize;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::{by_vehicle, horizon, tests::input};
    use super::*;
    use crate::pdlp::milp::backlog::plan::vehicles::Stop;

    // Give each class an ample regular truck. Move the cheap vehicle
    // through all three positions and vary which dates merit a visit.
    fn example(seed: usize) -> (Fleet, Trucks, usize) {
        let (mut f, mut n) = input(32 + seed % 32);

        for (i, b) in f.balances.iter_mut().enumerate() {
            b.amount = 1 + i / f.n + (i + seed) % 2;
            b.penalty = if i < f.n { 30 } else { 11 };
        }

        for stock in &mut f.stocks {
            stock.available = 50;
        }
        let mut data = Trucks::read(&f).unwrap();

        for t in 0..data.days {
            let cheap = (seed + t) % 3;
            data.regular[t] = 2;
            data.capacity[t] = [20; 3];
            data.capacity[t][cheap] = 2 + (seed as i64 % 3);

            for g in &mut data.classes {
                for (i, c) in g.customers.iter_mut().enumerate() {
                    let regular = c.stops[t][1] as usize;
                    let mut extra = Stop { ..f.stops[regular] };
                    extra.columns[0] = n as u16;
                    c.stops[t][2] = f.stops.len() as u16;
                    f.stops.push(extra);
                    n += 1;
                    let fee = 10 + ((seed + 7 * i + t) % 27) as i64;

                    for (id, &j) in c.stops[t].iter().enumerate() {
                        f.stops[j as usize].fee = if id == cheap { fee / 2 } else { fee };
                    }
                }
            }
        }
        (f, data, n)
    }

    #[test]
    fn reserved_visits_match_the_history_and_recover_all_shipments() {
        for seed in 0..32 {
            let (f, data, n) = example(seed);
            let layouts = data
                .classes
                .each_ref()
                .map(|g| Layout::read(&f, &data, g).unwrap());
            let [a, b] = reserve(&f, &data, layouts.each_ref()).unwrap();

            let mut x = vec![0.; n];
            let expected =
                horizon::allocate(&f, &data, layouts.each_ref(), &mut x, &|| false).unwrap();
            x.fill(0.);
            let bill = by_vehicle(&f, &data, &a, &b, &mut x, &|| false);
            assert_eq!(bill, Some(expected));
            let mut cost = 0.;
            let mut occupied = 0_u32;

            for g in &data.classes {
                let mut used = 0_u32;
                let mut loads = [[0.; 3]; 2];

                for c in &g.customers {
                    let mut sent = 0.;
                    let k = f.groups[c.group].streams[0];

                    for (t, row) in loads.iter_mut().enumerate() {
                        for (i, q) in row.iter_mut().enumerate() {
                            let s = &f.stops[c.stops[t][i] as usize];
                            let amount = x[s.columns[0] as usize];

                            if amount > 0. {
                                cost += s.fee as f64;
                                used |= 1 << (3 * t + i);
                            }

                            *q += amount;
                            sent += amount;
                            assert!(*q <= data.capacity[t][i] as f64);
                        }

                        let balance = &f.balances[t * f.n + k];
                        assert_eq!(sent + x[balance.column], balance.amount as f64);
                        // Each balance stores the saving through the end
                        // of the calendar. Charge only this date here.
                        let later = c.items[0].saved[t + 1];
                        cost += x[balance.column] * (balance.penalty - later) as f64;
                    }
                }
                assert_eq!(occupied & used, 0);
                occupied |= used;
            }
            assert_eq!(cost, expected as f64);
        }
    }

    #[test]
    fn two_profitable_stops_can_fit_exactly() {
        let (mut f, mut data, n) = example(0);

        // On the first date each tick saves 30. A fee of 30
        // requires two ticks for a strictly profitable service.
        for g in &data.classes {
            for c in &g.customers {
                f.stops[c.stops[0][0] as usize].fee = 30;
            }
        }

        for capacity in [3, 4, 5] {
            data.capacity[0][0] = capacity;
            let layouts = data
                .classes
                .each_ref()
                .map(|g| Layout::read(&f, &data, g).unwrap());
            let [a, b] = reserve(&f, &data, layouts.each_ref()).unwrap();
            let slot = a.slots[0];

            if capacity == 3 {
                assert_eq!((slot.capacity, slot.single), (1, 3));
            } else {
                assert_eq!((slot.capacity, slot.single), (capacity as usize, 0));
            }

            let mut x = vec![0.; n];
            let expected =
                horizon::allocate(&f, &data, layouts.each_ref(), &mut x, &|| false).unwrap();
            x.fill(0.);
            assert_eq!(
                by_vehicle(&f, &data, &a, &b, &mut x, &|| false),
                Some(expected)
            );
        }
    }

    #[test]
    fn reserving_trucks_needs_enough_stock_and_compatible_fees() {
        let (mut f, data, _) = example(0);
        let possible = |f: &Fleet| {
            let layouts = data
                .classes
                .each_ref()
                .map(|g| Layout::read(f, &data, g).unwrap());
            reserve(f, &data, layouts.each_ref()).is_some()
        };
        assert!(possible(&f));
        f.stocks[0].available = 1;
        assert!(!possible(&f));
        f.stocks[0].available = 50;

        // Both classes would pay extra if allocated the last truck.
        for g in &data.classes {
            f.stops[g.customers[0].stops[0][2] as usize].fee += 1;
        }
        assert!(!possible(&f));
    }
}
