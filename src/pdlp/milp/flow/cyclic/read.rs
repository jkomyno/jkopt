//! Read a relaxation. Every discarded condition is checked on the lift.

use super::super::super::{links::gated_columns, rounding::product, units};
use super::{Bill, Inventory, PRICE, Period, Problem, QUANTITY, binary_mask, effort};

const MAX_FEES: usize = u16::BITS as usize;
const MAX_MASKS: usize = 1 << 22;
const MAX_WORK: u64 = 1 << 24;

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
fn links(p: &Problem, binary: &[bool], order: &[bool]) -> Vec<(u16, u16)> {
    // At most 1,024 switches and 2,064 continuous variables.
    let mut switches = Vec::new();

    for i in 0..p.num_rows() {
        if let Some((gate, columns)) = gated_columns(p, binary, i) {
            for j in columns.filter(|&j| order[j]) {
                switches.push((j as u16, gate as u16));
            }
        }
    }

    switches.sort_unstable();
    switches.dedup();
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

// Replace each private bill by its defining linear form. The other
// variables can be priced directly as well. Insist on exact ratios
// and products before adding the two prices in fixed point.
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
                    && !binary[j]
                    && vars.lower()[j] <= 0.
                    && vars.upper()[j] == f64::INFINITY
            }) else {
                continue;
            };
            let pivot = values[k];
            let cost = p.objective()[cols[k] as usize] * p.sense().sign();

            for (&j, &v) in cols.iter().zip(values) {
                if j == cols[k] {
                    continue;
                }

                let ratio = -units::quotient(v, pivot.abs())? * pivot.signum();

                // A nonnegative bill should be implied by its inputs. Leave
                // private capacity slacks to the inequality projector.
                if vars.lower()[cols[k] as usize] == 0.
                    && (ratio < 0. || vars.lower()[j as usize] < 0.)
                {
                    return None;
                }
                let (lo, hi) = product(cost, ratio);

                if lo != hi {
                    return None;
                }

                let r = &mut rates[j as usize];
                *r += scaled(lo, PRICE, 80)?;

                if r.abs() > 1 << 80 {
                    return None;
                }
            }
            bills.push((i, cols[k] as usize, pivot));
        }
    }

    // Stock and purchases are bounded by capacity. Their marginal
    // prices may have either sign after shifting a balance. Only
    // switches must be free or costly to enable.
    (rates.iter().zip(binary).all(|(&r, &bit)| !bit || r >= 0) && bills.len() == outputs)
        .then_some((rates, bills))
}

fn triggers(links: &[(u16, u16)], order: usize) -> impl Iterator<Item = usize> {
    let start = links.partition_point(|&(j, _)| usize::from(j) < order);
    links[start..]
        .iter()
        .take_while(move |&&(j, _)| usize::from(j) == order)
        .map(|&(_, g)| usize::from(g))
}

impl Inventory {
    // When the relaxed plan uses two mutually exclusive switches,
    // assign each switch a distinct code. An order can be positive
    // only if all its switches match the selected code. An unused
    // switch imposes no condition, so every feasible plan keeps an extension.
    pub(super) fn restrict(&mut self, p: &Problem, x: &[f64], row: usize) -> bool {
        let (cols, a) = p.constraints().row(row);

        if cols.len() < 2 {
            return false;
        }

        let sign = a[0].signum();
        let limit = if sign > 0. {
            p.row_bounds().upper()[row]
        } else {
            -p.row_bounds().lower()[row]
        };

        // Even the two smallest triggers at one exceed the limit.
        if limit < 0.
            || !limit.is_finite()
            || cols
                .iter()
                .zip(a)
                .any(|(&j, &v)| p.var_bounds().lower()[j as usize] < 0. || 2. * sign * v <= limit)
        {
            return false;
        }

        let mut active = self
            .switches
            .iter()
            .map(|&(_, j)| j)
            .filter(|&j| x[usize::from(j)] > 0. && cols.binary_search(&u32::from(j)).is_ok());
        let Some(first) = active.next() else {
            return false;
        };

        if !active.any(|j| j != first) {
            return false;
        }

        let start = self.fees.len();
        let extra = cols.len().next_power_of_two().ilog2() as usize;
        let width = start + extra;

        if width > MAX_FEES
            || self.cycles.len() << width > MAX_MASKS
            || self.work << extra > MAX_WORK
        {
            return false;
        }

        self.work <<= extra;
        self.fees.resize(width, 0);

        let bits = (((1usize << extra) - 1) << start) as u16;

        for stage in self.cycles.iter_mut().flatten() {
            for gate in triggers(&self.switches, stage.order) {
                if let Ok(k) = cols.binary_search(&(gate as u32)) {
                    let code = (k << start) as u16;
                    stage.required |= code;
                    stage.excluded |= bits & !code;
                }
            }
        }
        true
    }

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
        let switches = links(p, &binary, &order);

        // After deduplication a gate can serve at most 1,024 orders.
        let mut uses = vec![0u16; n];

        for &(_, gate) in &switches {
            uses[usize::from(gate)] += 1;
        }

        let mut fees = Vec::new();

        let mut bits = vec![0u16; n];

        for &j in ids {
            if uses[j] > 1 && rates[j] > 0 {
                if fees.len() == MAX_FEES {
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
            let mut used = 0_u16;
            let mut j = first;

            loop {
                let (t, mut stage) = next[j].take()?;

                if stage.capacity < stage.demand {
                    return None;
                }

                for gate in triggers(&switches, stage.order) {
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

            if cycle.len() > super::MAX_PERIODS
                || (cycles.len() + 1) << fees.len() > MAX_MASKS
                || stop()
            {
                return None;
            }
            work += effort(&cycle) * ((1 << used.count_ones()) + 1);

            if work > MAX_WORK {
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
            work,
        })
    }
}
