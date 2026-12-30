//! Verify compatibility and the incidence of every paid switch.
//! Infer the classes from signed links, with no row order convention.

use super::{CLIENTS, Customer, Fleet, PERIODS, PRODUCTS, Trucks};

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
            small: [0; PERIODS],
            classes: Default::default(),
        };
        let mut seen = vec![false; f.vehicles.len()];
        for stop in &f.stops[first.first..first.end] {
            let t = stop.day;
            let idx = sizes[t];
            if idx >= 3 || stop.mode == 0 || std::mem::replace(&mut seen[stop.vehicle], true) {
                return None;
            }
            carrier[t][idx] = stop.vehicle;
            modes[t][idx] = stop.mode;
            sizes[t] += 1;
            if idx == 0 {
                data.small[t] = f.vehicles[stop.vehicle].free;
            }
        }
        if sizes[..days].iter().any(|&v| v < 2) {
            return None;
        }
        let mut gates = vec![u16::MAX; f.stops.iter().map(|s| s.gate as usize + 1).max()?];
        for g in &f.groups {
            let mut customer = Customer {
                count: g.len,
                ..Default::default()
            };
            let mut assigned = [0u8; PERIODS];
            let mut class = None;
            for stop in &f.stops[g.first..g.end] {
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
                for (p, &weight) in customer.items[..g.len].iter_mut().zip(&stop.weight) {
                    if p.weight != 0 && p.weight != weight {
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
        Some(data)
    }
}
