//! Recover disjoint demand and response equations before relaxing any
//! side constraints. All positive-cost free variables need a lower face.

use super::super::binary_mask;
use super::{Charge, Demand, GROUPS, Limit, Model, Problem, Response, Route, rounding};
use crate::Sense;

pub(super) fn entries(p: &Problem, i: usize) -> impl Iterator<Item = (usize, f64)> {
    let (js, vs) = p.constraints().row(i);
    js.iter().zip(vs).map(|(&j, &v)| (j as usize, v))
}

pub(super) fn rhs(p: &Problem, (i, divisor): (usize, f64)) -> f64 {
    if divisor > 0. {
        p.row_bounds().lower()[i] / divisor
    } else {
        p.row_bounds().upper()[i] / divisor
    }
}

// Integer normalization may leave a tariff variable with a non-unit
// coefficient. Use that face only if dividing the entire row is exact.
fn divisible(p: &Problem, i: usize, side: f64, divisor: f64) -> bool {
    let exact = |v| {
        let (lo, hi) = rounding::quotient(v, divisor);
        lo == hi && lo.is_finite()
    };
    divisor.abs() == 1. || exact(side) && entries(p, i).all(|(_, v)| exact(v))
}

// Temporary state per input column. A flow names its controlling
// switch. Only switches carry a sign. A response can own both
// branches and tariffs, and index zero denotes a shared cost.
#[derive(Clone, Copy, Default)]
struct Column {
    switch: Option<u16>,
    sign: i8,
    primary: bool,
    owner: u8,
}

// Rewrite a switch-only quota in the direction in which all
// activations have positive coefficients. Only exact shifts may be
// used to recognize compulsory responses and pairwise conflicts.
fn quota(p: &Problem, i: usize, columns: &[Column]) -> Option<f64> {
    let (j, v) = entries(p, i).next()?;
    let sign = v.signum() * f64::from(columns[j].sign);
    let mut cap = if sign > 0. {
        p.row_bounds().upper()[i]
    } else {
        -p.row_bounds().lower()[i]
    };

    if !cap.is_finite() {
        return None;
    }
    for (j, a) in entries(p, i) {
        if sign * a * f64::from(columns[j].sign) <= 0. {
            return None;
        }
        if columns[j].sign < 0 {
            let (lo, hi) = rounding::sum(cap, -sign * a);

            if lo != hi || !lo.is_finite() {
                return None;
            }
            cap = lo;
        }
    }
    Some(cap)
}

fn capacity(v: f64) -> Option<u32> {
    let scaled = v * 256.;
    ((0.0..=1e9).contains(&scaled) && scaled.fract() == 0.).then_some(scaled as u32)
}

fn response(takes: Vec<i64>, branches: Vec<usize>) -> Response {
    Response {
        takes,
        branches,
        limits: Vec::new(),
        charges: Vec::new(),
    }
}

impl Model {
    pub(super) fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        let n = p.num_vars();
        let lo = p.var_bounds().lower();
        let c = p.objective();

        if ids.is_empty()
            || ids.len() > super::MAX_ROUTES
            || n < 2 * ids.len() + 1
            || n > 1536
            || p.num_rows() > 4096
            || p.constraints().nnz() > 300_000
            || p.sense() != Sense::Minimize
        {
            return None;
        }
        let binary = binary_mask(p.var_bounds(), ids)?;
        let rows = p.row_bounds();

        let mut columns = vec![Column::default(); n];

        for i in 0..p.num_rows() {
            if p.constraints().row(i).0.len() != 2 {
                continue;
            }

            for (s, b) in [(1., rows.upper()[i]), (-1., -rows.lower()[i])] {
                if !b.is_finite() || b < 0. {
                    continue;
                }

                let Some((j, _)) =
                    entries(p, i).find(|&(j, v)| !binary[j] && lo[j] >= 0. && v * s > 0.)
                else {
                    continue;
                };

                // Either x <= M y or x <= M (1-y). Keep the
                // original columns so postsolve never needs a copy.
                if let Some((k, v)) = entries(p, i).find(|&(k, _)| binary[k]) {
                    let direction = if b == 0. && v * s < 0. {
                        1
                    } else if v * s == b && b > 0. {
                        -1
                    } else {
                        continue;
                    };

                    if columns[j].switch == Some(k as u16) && columns[k].sign == direction {
                        continue;
                    }
                    if columns[j].switch.is_some() || columns[k].sign != 0 {
                        return None;
                    }
                    columns[k].sign = direction;
                    columns[j].switch = Some(k as u16);
                }
            }
        }

        if ids.iter().any(|&j| columns[j].sign == 0) {
            return None;
        }

        // Every switch now owns one nonnegative flow. Omit switches
        // and auxiliary columns from all dense tables below.
        let count = ids.len();
        let mut routes = Vec::with_capacity(count);

        let mut slot = vec![u16::MAX; n];

        for (j, g) in columns.iter().enumerate() {
            if let Some(switch) = g.switch {
                let k = usize::from(switch);
                // Both raw columns refer to the same route.
                slot[j] = routes.len() as u16;
                slot[k] = slot[j];
                routes.push(Route {
                    flow: j as u16,
                    switch,
                    sign: columns[k].sign,
                });
            }
        }

        let mut demands = Vec::new();

        // The last slot (one past the gated flows) always
        // carries zero. It groups rows independent of branch decisions.
        let mut responses = vec![response(vec![0; count + 1], vec![count])];

        let mut switches = Vec::new();

        let mut conflicts = Vec::new();

        for i in 0..p.num_rows() {
            let b = rows.lower()[i];
            let h = rows.upper()[i];

            if b == 0.
                || b != h
                || !entries(p, i).all(|(j, v)| columns[j].switch.is_some() && v.abs() == 1.)
            {
                continue;
            }

            if entries(p, i).all(|(_, v)| v.signum() == b.signum()) {
                if b.abs() > 65536. || b.fract() != 0. {
                    return None;
                }

                let mut choices = Vec::with_capacity(p.constraints().row(i).0.len());

                for (j, _) in entries(p, i) {
                    let s = usize::from(slot[j]);
                    let route = routes[s];

                    if columns[j].primary || route.fee(c) <= 0. {
                        return None;
                    }

                    columns[j].primary = true;
                    columns[route.switch()].primary = true;
                    choices.push(s);
                }

                demands.push(Demand {
                    amount: b.abs() as i64,
                    routes: choices,
                });
            }
        }

        // Resolve demand membership first. Moving cost through a
        // response equation can change every flow price, and shifting
        // an exact choice can give every branch a nonzero fee.
        for i in 0..p.num_rows() {
            if entries(p, i).all(|(j, _)| binary[j]) {
                let Some(cap) = quota(p, i, &columns) else {
                    continue;
                };

                if entries(p, i).all(|(_, v)| v.abs() == cap) {
                    switches.push(i);
                }

                if p.constraints().row(i).0.len() <= 48 {
                    for (j, a) in entries(p, i).filter(|&(j, _)| columns[j].primary) {
                        for (k, v) in entries(p, i) {
                            if columns[k].primary
                                && j != k
                                && rounding::sum(a.abs(), v.abs()).0 > cap
                            {
                                if conflicts.is_empty() {
                                    conflicts.resize_with(count, Vec::new);
                                }
                                conflicts[usize::from(slot[j])].push(slot[k]);
                            }
                        }
                    }
                }

                continue;
            }

            if rows.lower()[i] != 0.
                || rows.upper()[i] != 0.
                || !entries(p, i).all(|(j, v)| columns[j].switch.is_some() && v.abs() == 1.)
            {
                continue;
            }

            if responses.len() == 32 {
                return None;
            }

            let mut takes = vec![0; count + 1];
            let mut branches = Vec::new();
            let mut direction = None;

            for (j, v) in entries(p, i) {
                let s = if columns[j].primary {
                    takes[usize::from(slot[j])] = 1;
                    -v
                } else {
                    if columns[j].owner != 0 {
                        return None;
                    }
                    columns[j].owner = responses.len() as u8;
                    branches.push(usize::from(slot[j]));
                    v
                };

                if direction.replace(s).is_some_and(|old| old != s) {
                    return None;
                }
            }

            if branches.is_empty() || takes.iter().all(|&v| v == 0) {
                return None;
            }
            responses.push(response(takes, branches));
        }

        if !(2..=GROUPS).contains(&demands.len())
            || !(2..=32).contains(&responses.len())
            || demands.iter().map(|d| d.amount).sum::<i64>() > 65536
            || (0..n).any(|j| {
                columns[j].switch.is_some() && !columns[j].primary && columns[j].owner == 0
            })
        {
            return None;
        }

        for r in responses.iter().skip(1) {
            // Exclusivity alone allows a free response of zero
            // volume. Charging the chosen gate also requires one
            // branch to open even when the response is empty.
            let charged = r.branches.iter().any(|&j| c[routes[j].switch()] != 0.);

            if !switches.iter().any(|&i| {
                let cols = p.constraints().row(i).0;
                (!charged || (cols.len() == r.branches.len() && rows.lower()[i] == rows.upper()[i]))
                    && r.branches
                        .iter()
                        .all(|&j| cols.contains(&(u32::from(routes[j].switch))))
            }) {
                return None;
            }
        }

        let feeds = |d: &Demand| {
            d.routes
                .iter()
                .any(|&j| responses.iter().any(|r| r.takes[j] != 0))
        };
        demands.sort_unstable_by_key(|d| (!feeds(d), d.routes.len()));
        let feeding = demands.iter().take_while(|d| feeds(d)).count();

        if feeding == 0 || feeding == demands.len() {
            return None;
        }

        // The only remaining columns are auxiliaries. Give the
        // priced ones a compact index, in original column order.
        // Route and tariff indices never address the same table.
        let mut charges = Vec::with_capacity((n - 2 * count).min(super::MAX_CHARGES));

        for j in 0..n {
            if slot[j] != u16::MAX || c[j] == 0. {
                continue;
            }

            // A dropped variable cannot give a negative contribution.
            if c[j] < 0. {
                return None;
            }

            slot[j] = charges.len() as u16;
            charges.push(Charge {
                increment: false,
                col: j,
                faces: Vec::new(),
            });
        }

        // Keep only inequalities with a single response group. The
        // dropped constraints still have to pass the primal check.
        let mut load = vec![0; count + 1];

        for i in 0..p.num_rows() {
            let mut k = 0;
            let mut z = None;
            let mut sign = None;
            let mut valid = true;

            for (j, v) in entries(p, i) {
                if columns[j].switch.is_none() {
                    if binary[j] || z.replace((j, v)).is_some() {
                        valid = false;
                        break;
                    }

                    continue;
                }
                if columns[j].owner != 0 {
                    if k != 0 && k != columns[j].owner {
                        valid = false;
                        break;
                    }
                    k = columns[j].owner;
                }

                if sign.replace(v.signum()).is_some_and(|s| s != v.signum()) {
                    valid = false;
                    break;
                }
            }

            if !valid {
                continue;
            }

            let Some(s) = sign else {
                continue;
            };
            let b = if s > 0. {
                rows.upper()[i]
            } else {
                -rows.lower()[i]
            };

            if !b.is_finite() {
                continue;
            }

            if let Some((j, v)) = z {
                if v.signum() == -s
                    && c[j] > 0.
                    && (columns[j].owner == 0 || k == 0 || columns[j].owner == k)
                    && divisible(p, i, b, v)
                {
                    columns[j].owner = columns[j].owner.max(k);
                    charges[usize::from(slot[j])].faces.push((i, v));
                }
            } else if rows.lower()[i] != rows.upper()[i]
                && let Some(cap) = capacity(b)
            {
                load.fill(0);

                for (j, v) in entries(p, i) {
                    load[usize::from(slot[j])] = capacity(v * s)?;
                }

                // Even if each demand chooses its heaviest route
                // and the response its heaviest branch, some resources
                // can never overflow. Drop them before building the LP.
                let r = &responses[usize::from(k)];
                let branch = r.branches.iter().map(|&j| i64::from(load[j])).max()?;
                let mut peak = 0;

                for (index, d) in demands.iter().enumerate() {
                    let rate = d
                        .routes
                        .iter()
                        .map(|&j| i64::from(load[j]) + r.takes[j] * branch)
                        .max()?;
                    peak += d.amount * rate;

                    if peak > i64::from(cap) {
                        responses[usize::from(k)].limits.push(Limit {
                            row: i as u16,
                            offset: 0,
                            capacity: cap,
                            partial: index < feeding,
                        });
                        break;
                    }
                }
            }
        }

        // A nonnegative auxiliary with no usable plane can
        // contribute zero to a bound. Every other priced column
        // must have at least two usable planes.
        charges.retain(|z| !z.faces.is_empty() || lo[z.col] < 0.);

        if charges.is_empty() || charges.len() > super::MAX_CHARGES {
            return None;
        }

        for (i, z) in charges.iter_mut().enumerate() {
            if z.faces.len() < 2 {
                return None;
            }

            z.faces
                .sort_unstable_by(|&a, &b| rhs(p, b).total_cmp(&rhs(p, a)));
            responses[usize::from(columns[z.col].owner)].charges.push(i);
        }

        // Revisit only retained rows, so the common coefficient table
        // needs a single allocation even for very sparse objectives.
        let size = responses.iter().map(|r| r.limits.len()).sum::<usize>() * (count + 1);
        let mut loads = Vec::with_capacity(size);

        for row in responses.iter_mut().flat_map(|r| &mut r.limits) {
            row.offset = loads.len();
            loads.resize(row.offset + count + 1, 0);

            for (j, v) in entries(p, usize::from(row.row)) {
                loads[row.offset + usize::from(slot[j])] = capacity(v.abs())?;
            }
        }

        Some(Self {
            routes,
            slot,
            demands,
            loads,
            feeding,
            responses,
            charges,
            conflicts,
        })
    }
}
