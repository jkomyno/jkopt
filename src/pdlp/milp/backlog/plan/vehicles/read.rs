//! Infer shared space, compatible products and inventory pools from
//! the original shipment columns. Ignore names and row order.

use super::super::{gated_columns, read::small};
use super::{
    DATES, Fleet, Group, ITEMS, NONE, Orders, Problem, Stock, Stop, Vehicle, calendar, members,
};
use std::cmp::Reverse;

#[derive(Default, Clone, Copy)]
pub(super) struct Space {
    pub(super) vehicle: u16,
    width: u16,
    pub(super) weight: u32,
}

// An unpriced activation may already be fixed open by presolve.
// Prefer the row covering the most shipments. Assign each load to
// one row only, even when capacities are duplicated or overlap.
pub(super) fn carriers(
    p: &Problem,
    o: &Orders,
    cell: &[usize],
) -> Option<(Vec<Space>, Vec<Vehicle>)> {
    let mut space = vec![Space::default(); p.num_vars()];
    let mut vehicles = Vec::new();
    let rows = p.row_bounds();
    let mut seen = [0u16; super::super::super::LIMIT];
    let flow = |j: usize| cell[j] != NONE && o.link[j].gate != NONE;

    for i in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(i);

        if cols.len() < 2 {
            continue;
        }

        let (gate, limit) = if let Some((gate, _)) = gated_columns(p, &o.integer, i) {
            if p.objective()[gate] != 0. {
                continue;
            }

            let k = cols.iter().position(|&j| j as usize == gate)?;
            (gate, a[k].abs())
        } else if cols.iter().all(|&j| flow(j as usize)) {
            if a.iter().all(|&v| v > 0.) {
                (NONE, rows.upper()[i])
            } else if a.iter().all(|&v| v < 0.) {
                (NONE, -rows.lower()[i])
            } else {
                continue;
            }
        } else {
            continue;
        };

        let Some(free) = small(limit) else { continue };
        let width = (cols.len() - usize::from(gate != NONE)) as u16;

        // A vehicle can offer only one shipment for a given balance.
        // This excludes limits combining several vehicles for one order.
        if cols.iter().any(|&j| {
            let j = j as usize;
            flow(j) && std::mem::replace(&mut seen[cell[j]], (i + 1) as u16) == (i + 1) as u16
        }) {
            continue;
        }

        let vehicle = vehicles.len() as u16;
        let mut used = false;

        for (&j, &v) in cols.iter().zip(a) {
            let j = j as usize;

            if j != gate && flow(j) && width > space[j].width && v != 0. {
                space[j] = Space {
                    vehicle,
                    width,
                    weight: small(v.abs())? as u32,
                };

                used = true;
            }
        }
        if used {
            vehicles.push(Vehicle {
                free,
                mode: 0,
                used: 0,
            });
        }
    }

    Some((space, vehicles))
}

impl Fleet {
    pub(super) fn read(p: &Problem, o: &Orders) -> Option<Self> {
        Self::from_orders(p, o, true)
    }

    pub(super) fn from_orders(p: &Problem, o: &Orders, wide_only: bool) -> Option<Self> {
        let n = o.last.iter().filter(|&&b| b).count();

        if !(2..=32).contains(&n) || o.stages.len() > n * DATES {
            return None;
        }
        let (mut balances, cell) = calendar::timeline(p, o, n)?;

        // Keep small calendars on their exact path. Introducing a
        // heuristic incumbent can suppress other root repairs there.
        if wide_only && calendar::dimensions(n, &balances, |_| {}).is_some() {
            return None;
        }
        let days = balances.len() / n;
        let flow = |j: usize| cell[j] != NONE && o.link[j].gate != NONE;

        let (space, vehicles) = carriers(p, o, &cell)?;
        let mut routes = Vec::new();

        for j in 0..p.num_vars() {
            if !flow(j) {
                continue;
            }
            if space[j].width == 0 {
                return None;
            }
            routes.push((o.link[j].gate, o.link[j].mode, cell[j], j));
        }
        routes.sort_unstable();

        let mut stops = Vec::new();

        for batch in routes.chunk_by(|x, y| x.0 == y.0 && x.1 == y.1) {
            if batch.len() > ITEMS {
                return None;
            }
            let (gate, mode, slot, first) = batch[0];
            let mut offer = Stop {
                gate: gate as u16,
                mask: 0,
                day: slot / n,
                vehicle: space[first].vehicle as usize,
                mode,
                fee: small(p.sense().sign() * p.objective()[gate])?,
                weight: [0; ITEMS],
                columns: [0; ITEMS],
            };

            for (k, &(_, _, slot, j)) in batch.iter().enumerate() {
                let bit = 1 << (slot % n);
                let s = space[j];

                if s.vehicle as usize != offer.vehicle
                    || offer.day != slot / n
                    || offer.mask & bit != 0
                    || s.weight == 0
                {
                    return None;
                }
                offer.mask |= bit;
                offer.columns[k] = j as u16;
                offer.weight[k] = i64::from(s.weight);
            }
            stops.push(offer);
        }

        stops.sort_unstable_by_key(|s| (s.mask, s.day, s.fee, vehicles[s.vehicle].free));
        let stocks = calendar::supplies(p, o, &cell, n, &balances, flow)?;

        if stocks.is_empty() {
            return None;
        }
        let pools = stocks.len() / days;

        // Keep cumulative available stock. Later reservations subtract
        // the delivered amount from this date and all following ones.
        for k in 0..n {
            let mut total = 0;
            let mut suffix = 0;

            for t in 0..days {
                let b = &mut balances[t * n + k];
                total += b.amount;
                b.amount = total;
                let b = &mut balances[(days - t - 1) * n + k];
                suffix += b.penalty;
                b.penalty = suffix;
            }
        }

        let mut groups = Vec::new();
        let mut covered = 0;
        let mut first = 0;

        for choices in stops.chunk_by(|a, b| a.mask == b.mask) {
            let set = choices[0].mask;

            if covered & set != 0 {
                return None;
            }
            covered |= set;
            let mut g = Group {
                streams: [0; ITEMS],
                sources: [0; ITEMS],
                len: set.count_ones() as usize,
                first,
                end: first + choices.len(),
                priority: (0, 0),
            };

            for (j, k) in members(set).enumerate() {
                g.streams[j] = k;
                g.sources[j] = stocks[..pools]
                    .iter()
                    .position(|s| s.streams & (1 << k) != 0)?;

                g.priority = g
                    .priority
                    .max((balances[(days - 1) * n + k].penalty, balances[k].penalty));
            }

            first = g.end;
            groups.push(g);
        }

        if groups.len() < 2 {
            return None;
        }

        groups.sort_unstable_by_key(|g| Reverse(g.priority));
        let stocks = stocks
            .into_iter()
            .enumerate()
            .map(|(i, s)| {
                let available = members(s.streams)
                    .map(|k| balances[(i / pools) * n + k].amount as i64)
                    .sum::<i64>()
                    - s.deficit;
                (available >= 0).then_some(Stock {
                    column: s.column,
                    available,
                })
            })
            .collect::<Option<Vec<_>>>()?;

        Some(Self {
            n,
            days,
            balances,
            stocks,
            vehicles,
            stops,
            groups,
        })
    }
}
