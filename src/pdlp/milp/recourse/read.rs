//! Recover disjoint demand and response equations before relaxing any
//! side constraints. All positive-cost free variables need a lower face.

use super::super::binary_mask;
use super::{Charge, Demand, GROUPS, Limit, Model, Problem, Response, rounding};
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

// Rewrite a switch-only quota in the direction in which all
// activations have positive coefficients. Only exact shifts may be
// used to recognize compulsory responses and pairwise conflicts.
fn quota(p: &Problem, i: usize, active: &[i8]) -> Option<f64> {
    let (j, v) = entries(p, i).next()?;
    let sign = v.signum() * f64::from(active[j]);
    let mut cap = if sign > 0. {
        p.row_bounds().upper()[i]
    } else {
        -p.row_bounds().lower()[i]
    };

    if !cap.is_finite() {
        return None;
    }
    for (j, a) in entries(p, i) {
        if sign * a * f64::from(active[j]) <= 0. {
            return None;
        }
        if active[j] < 0 {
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

        let mut gate = vec![n; n];

        let mut active = vec![0_i8; n];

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

                    if gate[j] == k && active[k] == direction {
                        continue;
                    }
                    if gate[j] != n || active[k] != 0 {
                        return None;
                    }
                    active[k] = direction;
                    gate[j] = k;
                }
            }
        }

        if ids.iter().any(|&j| active[j] == 0) {
            return None;
        }

        // Every switch now owns one nonnegative flow. Omit switches
        // and auxiliary columns from all dense tables below.
        let count = ids.len();
        let mut column = Vec::with_capacity(count);

        let mut slot = vec![usize::MAX; n];

        for (j, &k) in gate.iter().enumerate() {
            if k != n {
                // Flow and switch share a slot. The original columns
                // remain separate when we reconstruct a primal point.
                slot[j] = column.len();
                slot[k] = column.len();
                column.push(j);
            }
        }

        let mut demands = Vec::new();

        // The last slot (one past the gated flows) always
        // carries zero. It groups rows independent of branch decisions.
        let mut responses = vec![response(vec![0; count + 1], vec![count])];

        let mut branch = vec![0; n];

        let mut primary = vec![false; n];
        let mut switches = Vec::new();

        let mut conflicts = Vec::new();

        for i in 0..p.num_rows() {
            let b = rows.lower()[i];
            let h = rows.upper()[i];

            if b == 0. || b != h || !entries(p, i).all(|(j, v)| gate[j] != n && v.abs() == 1.) {
                continue;
            }

            if entries(p, i).all(|(_, v)| v.signum() == b.signum()) {
                if b.abs() > 65536. || b.fract() != 0. {
                    return None;
                }

                let mut routes = Vec::with_capacity(p.constraints().row(i).0.len());

                for (j, _) in entries(p, i) {
                    if primary[j] || c[gate[j]] * f64::from(active[gate[j]]) <= 0. {
                        return None;
                    }
                    // Mark both columns. Only primary switches
                    // participate in support conflicts.
                    primary[j] = true;
                    primary[gate[j]] = true;
                    routes.push(slot[j]);
                }
                demands.push(Demand {
                    amount: b.abs() as i64,
                    routes,
                });
            }
        }

        // Resolve demand membership first. Moving cost through a
        // response equation can change every flow price, and shifting
        // an exact choice can give every branch a nonzero fee.
        for i in 0..p.num_rows() {
            if entries(p, i).all(|(j, _)| binary[j]) {
                let Some(cap) = quota(p, i, &active) else {
                    continue;
                };

                if entries(p, i).all(|(_, v)| v.abs() == cap) {
                    switches.push(i);
                }

                if p.constraints().row(i).0.len() <= 48 {
                    for (j, a) in entries(p, i).filter(|&(j, _)| primary[j]) {
                        for (k, v) in entries(p, i) {
                            if primary[k] && j != k && rounding::sum(a.abs(), v.abs()).0 > cap {
                                if conflicts.is_empty() {
                                    conflicts.resize_with(count, Vec::new);
                                }
                                conflicts[slot[j]].push(slot[k] as u16);
                            }
                        }
                    }
                }

                continue;
            }

            if rows.lower()[i] != 0.
                || rows.upper()[i] != 0.
                || !entries(p, i).all(|(j, v)| gate[j] != n && v.abs() == 1.)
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
                let s = if primary[j] {
                    takes[slot[j]] = 1;
                    -v
                } else {
                    if branch[j] != 0 {
                        return None;
                    }
                    branch[j] = responses.len();
                    branches.push(slot[j]);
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
            || (0..n).any(|j| gate[j] != n && !primary[j] && branch[j] == 0)
        {
            return None;
        }

        for r in responses.iter().skip(1) {
            // Exclusivity alone allows a free response of zero
            // volume. Charging the chosen gate also requires one
            // branch to open even when the response is empty.
            let charged = r.branches.iter().any(|&j| c[gate[column[j]]] != 0.);

            if !switches.iter().any(|&i| {
                let cols = p.constraints().row(i).0;
                (!charged || (cols.len() == r.branches.len() && rows.lower()[i] == rows.upper()[i]))
                    && r.branches
                        .iter()
                        .all(|&j| cols.contains(&(gate[column[j]] as u32)))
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

        // Keep only inequalities with a single response group. The
        // dropped constraints still have to pass the primal check.
        let mut owners = vec![0; n];

        let mut faces = vec![vec![]; n];

        let mut load = vec![0; count + 1];

        for i in 0..p.num_rows() {
            let mut k = 0;
            let mut z = None;
            let mut sign = None;
            let mut valid = true;

            for (j, v) in entries(p, i) {
                if gate[j] == n {
                    if binary[j] || z.replace((j, v)).is_some() {
                        valid = false;
                        break;
                    }

                    continue;
                }
                if branch[j] != 0 {
                    if k != 0 && k != branch[j] {
                        valid = false;
                        break;
                    }
                    k = branch[j];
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
                    && (owners[j] == 0 || k == 0 || owners[j] == k)
                    && divisible(p, i, b, v)
                {
                    owners[j] = owners[j].max(k);
                    faces[j].push((i, v));
                }
            } else if rows.lower()[i] != rows.upper()[i]
                && let Some(cap) = capacity(b)
            {
                load.fill(0);

                for (j, v) in entries(p, i) {
                    load[slot[j]] = capacity(v * s)?;
                }

                // Even if each demand chooses its heaviest route
                // and the response its heaviest branch, some resources
                // can never overflow. Drop them before building the LP.
                let r = &responses[k];
                let branch = r.branches.iter().map(|&j| i64::from(load[j])).max()?;
                let mut peak = 0;

                for d in &demands {
                    let rate = d
                        .routes
                        .iter()
                        .map(|&j| i64::from(load[j]) + r.takes[j] * branch)
                        .max()?;
                    peak += d.amount * rate;

                    if peak > i64::from(cap) {
                        responses[k].limits.push(Limit {
                            row: i,
                            offset: 0,
                            capacity: i64::from(cap),
                        });
                        break;
                    }
                }
            }
        }

        let mut charges =
            Vec::with_capacity(faces.iter().filter(|planes| !planes.is_empty()).count());

        for (j, mut planes) in faces.into_iter().enumerate() {
            if planes.is_empty() {
                // Unpriced auxiliaries may only be dropped when
                // their objective contribution cannot be negative.
                if !binary[j] && gate[j] == n && (c[j] < 0. || lo[j] < 0. && c[j] != 0.) {
                    return None;
                }

                continue;
            }
            if planes.len() < 2 || charges.len() >= super::MAX_CHARGES {
                return None;
            }

            planes.sort_unstable_by(|&a, &b| rhs(p, b).total_cmp(&rhs(p, a)));
            responses[owners[j]].charges.push(charges.len());
            charges.push(Charge {
                increment: false,
                col: j,
                faces: planes,
            });
        }

        if charges.is_empty() {
            return None;
        }

        // Revisit only retained rows, so the common coefficient table
        // needs a single allocation even for very sparse objectives.
        let size = responses.iter().map(|r| r.limits.len()).sum::<usize>() * (count + 1);
        let mut loads = Vec::with_capacity(size);

        for row in responses.iter_mut().flat_map(|r| &mut r.limits) {
            row.offset = loads.len();
            loads.resize(row.offset + count + 1, 0);

            for (j, v) in entries(p, row.row) {
                loads[row.offset + slot[j]] = capacity(v.abs())?;
            }
        }

        gate.retain(|&j| j != n);

        Some(Self {
            column,
            slot,
            demands,
            loads,
            feeding,
            responses,
            charges,
            gate,
            active,
            conflicts,
        })
    }
}
