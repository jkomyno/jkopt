//! Verify compatibility and the incidence of every paid switch.
//! Infer the classes from signed links, with no row order convention.

use super::{CLIENTS, Customer, Fleet, PERIODS, PRODUCTS, Trucks};
use crate::pdlp::milp::integral::gcd;

impl Trucks {
    pub(super) fn read(f: &Fleet) -> Option<Self> {
        let days = f.days;
        let pools = f.stocks.len() / days;

        if days > PERIODS || pools > PRODUCTS || f.groups.len() > 2 * CLIENTS {
            return None;
        }
        let first = f.groups.first()?;
        let mut carrier = [[usize::MAX; 3]; PERIODS];
        let mut modes = [[0; 3]; PERIODS];
        let mut sizes = [0; PERIODS];
        let mut data = Trucks {
            days,
            capacity: [[0; 3]; PERIODS],
            large: [0; PERIODS],
            regular: [0; PERIODS],
            scale: 1,
            classes: Default::default(),
        };

        let mut seen = vec![false; f.vehicles.len()];
        let mut unit = 1;
        let mut scale = [[0; 3]; PERIODS];

        for stop in &f.stops[first.first..first.end] {
            let t = stop.day;
            let idx = sizes[t];

            if idx >= 3 || stop.mode == 0 || std::mem::replace(&mut seen[stop.vehicle], true) {
                return None;
            }
            carrier[t][idx] = stop.vehicle;
            modes[t][idx] = stop.mode;
            sizes[t] += 1;

            // The first product occurs on every vehicle. Its coefficient
            // determines how to restore a common unit when independently
            // scaled rows have lost different common factors.
            let weight = stop.weight[0];
            unit = unit / gcd(unit, weight) * weight;

            if unit > 1 << 20 {
                return None;
            }

            scale[t][idx] = weight;
        }

        for (t, &n) in sizes.iter().enumerate().take(days) {
            if n < 2 {
                return None;
            }

            for (id, multiple) in scale[t].iter_mut().enumerate().take(n) {
                *multiple = unit / *multiple;
                let capacity = f.vehicles[carrier[t][id]].free * *multiple;

                if capacity > 1 << 20 {
                    return None;
                }
                data.capacity[t][id] = capacity;

                if id > 0 {
                    data.large[t] = data.large[t].max(capacity);
                }
            }
            data.regular[t] = n as i64 - 1;
        }

        let mut gates = vec![u16::MAX; f.stops.iter().map(|s| s.gate as usize + 1).max()?];
        let mut weights = [0; PRODUCTS];

        for (index, g) in f.groups.iter().enumerate() {
            let mut customer = Customer {
                count: g.len,
                group: index,
                ..Default::default()
            };

            let mut assigned = [0u8; PERIODS];
            let mut class = None;

            for (j, stop) in f.stops[g.first..g.end].iter().enumerate() {
                let t = stop.day;
                let id = carrier[t].iter().position(|&id| id == stop.vehicle)?;
                let bit = 1 << id;

                if assigned[t] & bit != 0 || modes[t][id].abs() != stop.mode.abs() {
                    return None;
                }
                let color = usize::from(modes[t][id] != stop.mode);

                if class.replace(color).is_some_and(|last| last != color) {
                    return None;
                }

                // Repeated visits on the same paid switch are safe
                // only across opposite classes of this very vehicle.
                let prior = std::mem::replace(&mut gates[stop.gate as usize], stop.vehicle as u16);

                if prior != u16::MAX && prior as usize != stop.vehicle {
                    return None;
                }

                let i = usize::from(id > 0);

                if assigned[t] & !1 == 0 || i == 0 {
                    customer.fee[i][t] = stop.fee;
                } else {
                    customer.fee[i][t] = customer.fee[i][t].min(stop.fee);
                }
                assigned[t] |= bit;
                customer.stops[t][id] = (g.first + j) as u16;

                for (p, &weight) in customer.items[..g.len].iter_mut().zip(&stop.weight) {
                    let weight = weight * scale[t][id];

                    if weight > 1 << 20 || (p.weight != 0 && p.weight != weight) {
                        return None;
                    }
                    p.weight = weight;
                }
            }

            if (0..days).any(|t| assigned[t] != (1 << sizes[t]) - 1) {
                return None;
            }

            let side = &mut data.classes[class?];

            if side.customers.len() >= CLIENTS {
                return None;
            }

            for (j, p) in customer.items[..g.len].iter_mut().enumerate() {
                p.stock = g.sources[j];
                // Flow capacities use volume. Every unit in the same
                // inventory pool must occupy the same space.
                let old = std::mem::replace(&mut weights[p.stock], p.weight);

                if old != 0 && old != p.weight {
                    data.scale = 0;
                }
                side.weight[p.stock] = p.weight;
                side.supply[p.stock] = f.stocks[(days - 1) * pools + p.stock].available;
                let mut total = 0;

                for t in 0..days {
                    let b = &f.balances[t * f.n + g.streams[j]];
                    p.demand[t] = b.amount as i64 - total;
                    p.saved[t] = b.penalty;
                    total = b.amount as i64;
                    side.base += p.demand[t] * p.saved[t];
                }
                side.demand[p.stock] += total;
            }
            side.customers.push(customer);
        }

        if data.classes.iter().any(|g| g.customers.is_empty()) {
            return None;
        }

        // Measure the exact cost per unit of volume in a common
        // currency. Keep every scaled objective below 2^61, including
        // at most 2 * CLIENTS * PERIODS fees of at most 2^20 each.
        for w in weights.into_iter().filter(|&w| w > 0) {
            let next = data.scale / gcd(data.scale, w) * w;
            data.scale = if next <= 1 << 20 { next } else { 0 };
        }

        let base = data.classes[0].base + data.classes[1].base;

        if i128::from(base) * i128::from(data.scale) > 1 << 60 {
            data.scale = 0;
        }

        // Enumerate the side with fewer products first.
        let width = |c: &super::Class| c.customers.iter().map(|u| u.count).sum::<usize>();

        if width(&data.classes[1]) > width(&data.classes[0]) {
            data.classes.swap(0, 1);
        }
        Some(data)
    }
}
