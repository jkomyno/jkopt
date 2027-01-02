//! Read a relaxation. Every discarded condition is checked on the lift.

use super::super::super::{links::gated_columns, units};
use super::{Bill, Inventory, PRICE, Period, Problem, QUANTITY, binary_mask, effort};

// Up to 1,024 switches, 1,024 order and stock pairs and sixteen bills.
const MAX_SWITCHES: usize = 1024;
const MAX_CONTINUOUS: usize = 2 * 1024 + 16;
const MAX_COLUMNS: usize = MAX_SWITCHES + MAX_CONTINUOUS;
const MAX_FEES: usize = u16::BITS as usize;
const MAX_MASKS: usize = 1 << 22;
const MAX_WORK: u64 = 1 << 24;

pub(super) fn scaled(v: f64, scale: f64, bits: u32) -> Option<i128> {
    let n = v * scale;
    (n.fract() == 0. && n.abs() <= (1_u128 << bits) as f64).then_some(n as i128)
}

// A bill can be repriced by an equality. Its exact contribution may
// need more than the 53 bits of one binary64 number. Keep both pieces
// on the same integer price scale as the direct charge.
pub(super) fn bill_rate(price: f64, ratio: f64) -> Option<i128> {
    let rounded = price * ratio;
    let high = scaled(rounded, PRICE, 80)?;

    // Reject underflow before relying on a fused residual. Once
    // the rounded magnitude reaches 2^-60, all 106 possible
    // product bits are in the normal range.
    if high == 0 {
        return (price == 0. || ratio == 0.).then_some(0);
    }

    let tail = price.mul_add(ratio, -rounded);

    if tail == 0. {
        return Some(high);
    }
    let low = scaled(tail, PRICE, 80)?;
    let rate = high + low;
    (rate.abs() <= 1 << 80).then_some(rate)
}

fn amount(v: f64) -> Option<u32> {
    u32::try_from(scaled(v, QUANTITY, 30)?).ok()
}

// A production order can imply one or more binary switches. For an
// inequality sum(a_j x_j) <= M z we need only that the terms are
// nonnegative and M > 0. The lift will check the actual capacity.
fn links(p: &Problem, binary: &[bool], order: &[bool], reserve: usize) -> Vec<(u16, u16)> {
    // Reserve space for one local and one shared switch per order.
    let mut switches = Vec::with_capacity(reserve);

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

#[derive(Clone, Copy)]
struct Balance {
    next: u16,
    order: u16,
    demand: u32,
    capacity: u32,
}

// Identify the two inputs in each balance before matching its capacity.
// A missing capacity stays at zero and fails the positive demand check.
fn balances(
    p: &Problem,
    binary: &[bool],
    m: usize,
    order: &mut [bool],
) -> Option<Vec<Option<Balance>>> {
    let n = p.num_vars();
    let vars = p.var_bounds();
    let rows = p.row_bounds();
    let a = p.constraints();

    // Save the defining row of each stock. The input columns can
    // be classified once all output stocks are known. At most
    // 8,192 rows, numbered from one here to leave zero unused.
    let mut incoming = [0u16; MAX_COLUMNS];
    let mut count = 0;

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
            || std::mem::replace(&mut incoming[t], i as u16 + 1) != 0
        {
            return None;
        }

        count += 1;
    }

    if !(2..=1024).contains(&count) || !(2 * count..=2 * count + 16).contains(&m) {
        return None;
    }

    let mut next = vec![None; n];

    for (t, &index) in incoming[..n].iter().enumerate() {
        if index == 0 {
            continue;
        }
        let i = usize::from(index - 1);
        let (cols, _) = a.row(i);
        let mut inputs = cols.iter().map(|&j| j as usize).filter(|&j| j != t);
        let (a, b) = (inputs.next()?, inputs.next()?);
        let (s, x) = if incoming[a] != 0 { (a, b) } else { (b, a) };

        if incoming[s] == 0
            || incoming[x] != 0
            || std::mem::replace(&mut order[x], true)
            || next[s].is_some()
            || vars.lower()[s] < 0.
            || vars.lower()[x] < 0.
        {
            return None;
        }
        next[s] = Some(Balance {
            next: t as u16,
            order: x as u16,
            demand: amount(rows.lower()[i].abs())?,
            capacity: 0,
        });
    }

    for i in 0..p.num_rows() {
        let (&[u, v], &[a, b]) = a.row(i) else {
            continue;
        };

        if a != b || a.abs() != 1. {
            continue;
        }

        let (s, x) = if incoming[u as usize] != 0 {
            (u, v)
        } else {
            (v, u)
        };
        let cap = if a == 1. {
            rows.upper()[i]
        } else {
            -rows.lower()[i]
        };

        if let Some(stage) = &mut next[s as usize]
            && u32::from(stage.order) == x
            && let Some(value) = amount(cap)
        {
            stage.capacity = value;
        }
    }
    Some(next)
}

// Replace each private bill by its defining linear form. The other
// variables can be priced directly as well. The denominator
// must cancel exactly against the term or the price of the bill.
fn charges(p: &Problem, binary: &[bool], outputs: usize) -> Option<(Vec<i128>, Vec<Bill>)> {
    let mut rates = Vec::with_capacity(p.num_vars());

    for &v in p.objective() {
        rates.push(scaled(p.sense().sign() * v, PRICE, 80)?);
    }

    let mut bills = Vec::new();

    if outputs != 0 {
        let a = p.constraints();
        let vars = p.var_bounds();
        let rows = p.row_bounds();

        // At most 8,192 rows with one entry per column in each.
        let mut count = [0u16; MAX_COLUMNS];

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
            let mut divide_last = false;

            for (&j, &v) in cols.iter().zip(values) {
                if j == cols[k] {
                    continue;
                }

                // A nonnegative bill should be implied by its inputs. Leave
                // private capacity slacks to the inequality projector.
                if vars.lower()[cols[k] as usize] == 0.
                    && (v.is_sign_negative() == pivot.is_sign_negative()
                        || vars.lower()[j as usize] < 0.)
                {
                    return None;
                }
                let r = &mut rates[j as usize];
                *r += if let Some(ratio) = units::quotient(-v, pivot) {
                    bill_rate(cost, ratio)?
                } else {
                    // For a bill 3t = 2x at price 6, the weight 2/3
                    // rounds but the price contribution is exactly 4.
                    divide_last = true;
                    bill_rate(units::quotient(-cost, pivot)?, v)?
                };

                if r.abs() > 1 << 80 {
                    return None;
                }
            }
            bills.push(Bill {
                row: i as u16,
                output: cols[k] as u16,
                pivot,
                divide_last,
            });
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

        if !(1..=MAX_SWITCHES).contains(&ids.len())
            || !(4..=MAX_CONTINUOUS).contains(&m)
            || p.num_rows() > 8192
            || p.constraints().nnz() > 65536
            || stop()
        {
            return None;
        }

        let binary = binary_mask(p.var_bounds(), ids)?;

        let mut flags = [false; MAX_COLUMNS];
        let order = &mut flags[..n];
        let mut next = balances(p, &binary, m, order)?;
        let outputs = m - 2 * order.iter().filter(|&&b| b).count();
        let (rates, bills) = charges(p, &binary, outputs)?;
        let switches = links(p, &binary, order, m - outputs);

        // After deduplication a gate can serve at most 1,024 orders.
        let mut uses = [0u16; MAX_COLUMNS];

        for &(_, gate) in &switches {
            uses[usize::from(gate)] += 1;
        }

        let mut fees = Vec::new();

        let mut bits = [0u16; MAX_COLUMNS];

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
                let link = next[j].take()?;
                let t = usize::from(link.next);
                let mut stage = Period {
                    stock: j,
                    order: usize::from(link.order),
                    demand: link.demand,
                    capacity: link.capacity,
                    ..Period::default()
                };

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
