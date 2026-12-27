//! Read a relaxation. Every discarded condition is checked on the lift.

use super::{Bill, Inventory, PRICE, Period, Problem, QUANTITY, binary_mask, levels};

pub(super) fn scaled(v: f64, scale: f64, bits: u32) -> Option<i128> {
    let n = v * scale;
    (n.fract() == 0. && n.abs() <= (1_u128 << bits) as f64).then_some(n as i128)
}

fn amount(v: f64) -> Option<u32> {
    u32::try_from(scaled(v, QUANTITY, 30)?).ok()
}

// A production order can imply one or more binary switches. For an
// inequality sum(a_j x_j) <= M z we need only that the terms are
// nonnegative and M > 0. The lift will check the actual capacity.
fn links(p: &Problem, binary: &[bool], order: &[bool]) -> Vec<Vec<usize>> {
    let rows = p.row_bounds();
    let mut switches = vec![vec![]; p.num_vars()];
    for i in 0..p.num_rows() {
        let sign = if rows.upper()[i] == 0. {
            1.
        } else if rows.lower()[i] == 0. {
            -1.
        } else {
            continue;
        };
        let (cols, coefficients) = p.constraints().row(i);
        let mut negative = cols
            .iter()
            .zip(coefficients)
            .filter_map(|(&j, &a)| (sign * a < 0.).then_some(j as usize));
        let Some(gate) = negative.next() else {
            continue;
        };
        if !binary[gate]
            || negative.next().is_some()
            || cols
                .iter()
                .any(|&j| p.var_bounds().lower()[j as usize] < 0.)
        {
            continue;
        }
        for (&j, &a) in cols.iter().zip(coefficients) {
            if order[j as usize] && sign * a > 0. {
                switches[j as usize].push(gate);
            }
        }
    }
    switches
}

// Identify the two inputs in each balance before matching its capacity.
// A missing capacity stays at zero and fails the positive demand check.
fn balances(
    p: &Problem,
    binary: &[bool],
    m: usize,
    order: &mut [bool],
) -> Option<Vec<Option<(usize, Period)>>> {
    let n = p.num_vars();
    let vars = p.var_bounds();
    let rows = p.row_bounds();
    let a = p.constraints();
    let mut stock = vec![false; n];
    let mut balances = Vec::new();

    for i in 0..p.num_rows() {
        let (cols, values) = a.row(i);
        let lo = rows.lower()[i];
        let hi = rows.upper()[i];
        if lo != hi
            || lo == 0.
            || cols.len() != 3
            || cols.iter().any(|&j| binary[j as usize])
            || !values.iter().all(|v| v.abs() == 1.)
        {
            continue;
        }

        // s + x - t = demand, or its negation. The outgoing stock t
        // also identifies the incoming stock in the next equation.
        let k = values.iter().position(|&v| v == -lo.signum())?;
        let j = (k + 1) % 3;
        let h = (k + 2) % 3;
        let t = cols[k] as usize;
        if values[j] != values[h]
            || values[j] != lo.signum()
            || std::mem::replace(&mut stock[t], true)
        {
            return None;
        }
        balances.push((t, cols[j] as usize, cols[h] as usize, amount(lo.abs())?));
    }
    if !(2..=1024).contains(&balances.len())
        || !(2 * balances.len()..=2 * balances.len() + 16).contains(&m)
    {
        return None;
    }

    let mut next = (0..n).map(|_| None).collect::<Vec<_>>();
    for (t, a, b, demand) in balances {
        let (s, x) = if stock[a] { (a, b) } else { (b, a) };
        if !stock[s]
            || stock[x]
            || std::mem::replace(&mut order[x], true)
            || next[s].is_some()
            || vars.lower()[s] < 0.
            || vars.lower()[x] < 0.
        {
            return None;
        }
        next[s] = Some((
            t,
            Period {
                stock: s,
                order: x,
                demand,
                ..Period::default()
            },
        ));
    }

    for i in 0..p.num_rows() {
        let (&[u, v], &[a, b]) = a.row(i) else {
            continue;
        };
        if a != b || a.abs() != 1. {
            continue;
        }
        let (s, x) = if stock[u as usize] { (u, v) } else { (v, u) };
        let cap = if a == 1. {
            rows.upper()[i]
        } else {
            -rows.lower()[i]
        };
        if let Some((_, stage)) = &mut next[s as usize]
            && stage.order == x as usize
            && let Some(value) = amount(cap)
        {
            stage.capacity = value;
        }
    }
    Some(next)
}

// Substitute a linear cost total used only by its defining row.
// A nonnegative sum always fits the total's unbounded upper end.
fn charges(p: &Problem, binary: &[bool], outputs: usize) -> Option<(Vec<i128>, Vec<Bill>)> {
    let mut rates = p
        .objective()
        .iter()
        .map(|&v| scaled(p.sense().sign() * v, PRICE, 80))
        .collect::<Option<Vec<_>>>()?;
    let mut bills = Vec::new();
    if outputs != 0 {
        let a = p.constraints();
        let vars = p.var_bounds();
        let rows = p.row_bounds();
        let mut count = vec![0; p.num_vars()];
        for &j in a.col_idx() {
            count[j as usize] += 1;
        }
        for i in 0..p.num_rows() {
            if rows.lower()[i] != 0. || rows.upper()[i] != 0. {
                continue;
            }
            let (cols, values) = a.row(i);
            let Some(k) = cols.iter().position(|&j| {
                let j = j as usize;
                count[j] == 1
                    && rates[j] == PRICE as i128
                    && !binary[j]
                    && vars.lower()[j] <= 0.
                    && vars.upper()[j] == f64::INFINITY
            }) else {
                continue;
            };
            let sign = values[k];
            if sign.abs() != 1. {
                return None;
            }
            for (&j, &v) in cols.iter().zip(values) {
                if j != cols[k] {
                    let rate = &mut rates[j as usize];
                    if *rate != 0 {
                        return None;
                    }
                    *rate = scaled(-sign * v, PRICE, 80)?;
                }
            }
            bills.push((i, cols[k] as usize, sign));
        }
    }
    (rates.iter().all(|&r| r >= 0) && bills.len() == outputs).then_some((rates, bills))
}

impl Inventory {
    pub(super) fn read(p: &Problem, ids: &[usize], stop: &impl Fn() -> bool) -> Option<Self> {
        let n = p.num_vars();
        let m = n.checked_sub(ids.len())?;
        if !(1..=1024).contains(&ids.len())
            || !(4..=2064).contains(&m)
            || p.num_rows() > 8192
            || p.constraints().nnz() > 65536
            || stop()
        {
            return None;
        }

        let binary = binary_mask(p.var_bounds(), ids)?;
        let mut order = vec![false; n];
        let mut next = balances(p, &binary, m, &mut order)?;
        let outputs = m - 2 * order.iter().filter(|&&b| b).count();
        let (rates, bills) = charges(p, &binary, outputs)?;
        let mut switches = links(p, &binary, &order);
        let mut uses = vec![0; n];
        for gates in &mut switches {
            gates.sort_unstable();
            gates.dedup();
            for &j in gates.iter() {
                uses[j] += 1;
            }
        }
        let mut fees = Vec::new();
        let mut bits = vec![0; n];
        for &j in ids {
            if uses[j] > 1 && rates[j] > 0 {
                if fees.len() == 16 {
                    return None;
                }
                bits[j] = 1 << fees.len();
                fees.push(rates[j] * QUANTITY as i128);
            }
        }

        let mut cycles = Vec::new();
        let mut work = 0_u64;
        for first in 0..n {
            if next[first].is_none() {
                continue;
            }
            let mut cycle = vec![];
            let mut used = 0_usize;
            let mut j = first;
            loop {
                let (t, mut stage) = next[j].take()?;
                if stage.capacity < stage.demand {
                    return None;
                }
                for &gate in &switches[stage.order] {
                    if uses[gate] == 1 {
                        stage.setup += rates[gate] * QUANTITY as i128;
                    }
                    stage.required |= bits[gate];
                }
                used |= stage.required;
                cycle.push(stage);
                j = t;
                if j == first {
                    break;
                }
            }
            if cycle.len() > 128 || (cycles.len() + 1) << fees.len() > 1 << 22 || stop() {
                return None;
            }
            for k in 0..cycle.len() {
                cycle[k].levels = levels(&cycle, k);
            }
            let start = (0..cycle.len()).min_by_key(|&k| cycle[k].levels.len())?;
            cycle.rotate_left(start);
            let entries: u64 = cycle.iter().map(|p| p.levels.len() as u64).sum();
            work += entries * cycle[0].levels.len() as u64 * ((1 << used.count_ones()) + 1);
            if work > 1 << 24 {
                return None;
            }
            cycles.push(cycle);
        }
        Some(Self {
            cycles,
            fees,
            rates,
            switches,
            bills,
        })
    }
}
