//! Binary choices that consume capacity bought in whole lots.
//!
//! Each purchase appears in exactly one capacity inequality. Compute
//! the minimum cost of meeting every load on that resource once. A
//! partial selection then has a monotone lower bound, even with a
//! subsidy for a choice or a fixed allowance of capacity. The remaining
//! signed counts can describe routes, overlapping quotas or menus.

use super::{Incumbent, Problem, candidate, units};

mod groups;

const N: usize = u128::BITS as usize;
const CELLS: usize = 16 * 1024;
const VISITS: u64 = 200_000;
// All payments in the search are nonnegative. Saturation can only
// exclude outcomes that cannot beat a finite cost in this currency.
const INF: u32 = u32::MAX;

#[derive(Clone, Copy, Default)]
struct Rule {
    positive: u128,
    negative: u128,
    lower: i32,
    upper: i32,
}

impl Rule {
    fn read(p: &Problem, i: usize, mut local: impl FnMut(usize) -> usize) -> Option<Self> {
        // Keep impossible integral endpoints outside the range of
        // this count even after rounding its bounds inward.
        let end = N as i32 + 1;
        let b = p.row_bounds();
        let mut row = Self {
            lower: (b.lower()[i].ceil() as i32).clamp(-end, end),
            upper: (b.upper()[i].floor() as i32).clamp(-end, end),
            ..Self::default()
        };

        let (cols, vs) = p.constraints().row(i);

        for (&j, &v) in cols.iter().zip(vs) {
            let bit = 1u128 << local(j as usize);

            match v {
                1. => row.positive |= bit,
                -1. => row.negative |= bit,
                _ => return None,
            }
        }
        Some(row)
    }

    fn value(&self, x: u128) -> i32 {
        (x & self.positive).count_ones() as i32 - (x & self.negative).count_ones() as i32
    }

    fn reverse(&mut self, mask: u128) {
        let change = self.value(mask);
        self.lower -= change;
        self.upper -= change;
        let flip = (self.positive | self.negative) & mask;
        self.positive ^= flip;
        self.negative ^= flip;
    }

    fn missing(&self, x: u128) -> (u128, i32) {
        let value = self.value(x);

        if value < self.lower {
            (self.positive, self.lower - value)
        } else {
            (self.negative, value - self.upper)
        }
    }
}

// All table offsets fit in u16 because the combined number of cells
// is capped before allocating. Each accepted width includes demand 0.
#[derive(Clone, Copy, Default)]
struct Load {
    net: i32,
    width: u16,
    first: u16,
    last: u16,
}

impl Load {
    fn new(net: i32, width: usize) -> Self {
        debug_assert!((1..=CELLS).contains(&width));
        Self {
            net,
            width: width as u16,
            first: 0,
            last: 0,
        }
    }

    fn price(&self, table: &[u32]) -> u32 {
        table[self.last as usize + self.net.max(0) as usize]
    }

    // One row per seller keeps the predecessors needed to restore
    // individual quantities. The callback also records demand links.
    fn build(
        &mut self,
        p: &Problem,
        i: usize,
        table: &mut Vec<u32>,
        mut fee: impl FnMut(usize, u16, bool) -> Option<u32>,
    ) {
        let (cols, vs) = p.constraints().row(i);
        let width = self.width as usize;
        self.first = table.len() as u16;

        for (&j, &v) in cols.iter().zip(vs) {
            let j = j as usize;
            let size = v.abs() as u16;
            let Some(price) = fee(j, size, v < 0.) else {
                continue;
            };

            let pos = table.len();

            if pos == self.first as usize {
                table.resize(pos + width, INF);
                table[pos] = 0;
            } else {
                table.extend_from_within(pos - width..pos);
            }
            self.last = pos as u16;
            offer(
                &mut table[pos..],
                size as usize,
                price,
                p.var_bounds().upper()[j] as usize,
            );
        }
    }

    fn recover(
        &self,
        p: &Problem,
        i: usize,
        table: &[u32],
        x: &mut [f64],
        fee: impl Fn(usize) -> Option<u32>,
    ) -> Option<()> {
        if self.net <= 0 {
            return Some(());
        }
        let mut t = self.net as usize;
        let mut pos = self.last as usize;
        let (js, vs) = p.constraints().row(i);

        for (&j, &v) in js.iter().zip(vs).rev() {
            let j = j as usize;
            let Some(price) = fee(j) else {
                continue;
            };

            let amount = v.abs() as usize;
            let limit = (p.var_bounds().upper()[j] as usize).min(t.div_ceil(amount));
            let choose = (0..=limit).find(|&k| {
                let r = t.saturating_sub(k * amount);
                let prev = if r == 0 {
                    0
                } else if pos == self.first as usize {
                    INF
                } else {
                    table[pos - self.width as usize + r]
                };
                prev.saturating_add(price.saturating_mul(k as u32)) == table[pos + t]
            })?;
            x[j] = choose as f64;
            t = t.saturating_sub(choose * amount);

            if t == 0 {
                return Some(());
            }

            pos = pos.checked_sub(self.width as usize)?;
        }
        None
    }
}

// A choice can consume several resources. The links use one-based
// indices with 0 for the end. Both searches cap the number of links.
struct Use {
    resource: u8,
    units: u16,
    prev: u16,
}

struct Orders {
    rules: [Rule; N],
    count: usize,
    fees: [u32; N],
    supply: u128,
    reversed: u128,
    mixed: u128,
    discount: u128,
    involved: [u128; N],
    loads: [Load; N],
    head: [u16; N],
    uses: Vec<Use>,
    prices: Vec<u32>,
    left: u32,
    best: u32,
    choice: u128,
}

// Binary batches 1, 2, 4, ... plus a possible smaller final batch
// realize every allowed quantity. A batch that covers the entire
// remaining demand pays the price for residual demand zero.
fn offer(price: &mut [u32], size: usize, fee: u32, limit: usize) {
    let mut batch = 1;
    let mut left = limit.min((price.len() - 1).div_ceil(size));

    while left > 0 {
        let units = left.min(batch);
        let cost = fee.saturating_mul(units as u32);

        for i in (1..price.len()).rev() {
            price[i] = price[i].min(price[i.saturating_sub(units * size)].saturating_add(cost));
        }

        left -= units;
        batch *= 2;
    }
}

impl Orders {
    fn new(fees: [u32; N], limit: u64) -> Self {
        Self {
            rules: [Rule::default(); N],
            count: 0,
            fees,
            supply: 0,
            reversed: 0,
            mixed: 0,
            discount: 0,
            involved: [0; N],
            loads: [Load::default(); N],
            head: [0; N],
            uses: Vec::new(),
            prices: Vec::new(),
            left: limit.min(VISITS) as u32,
            best: INF,
            choice: 0,
        }
    }

    fn read(&mut self, p: &Problem, negative: u128) -> Option<(usize, usize)> {
        let a = p.constraints();
        let mut shared = 0u128;
        let mut any = 0u128;

        for &j in a.col_idx() {
            let bit = 1u128 << j;
            shared |= bit & any;
            any |= bit;
        }

        let mut forward = 0u128;
        let mut cells = 0;
        let mut terms = 0;

        for i in 0..p.num_rows() {
            // Orient a purchase from its cheapest endpoint. A free
            // private offer can be oriented either way.
            let purchase = |j: u32, v: f64| {
                shared >> j & 1 == 0
                    && (self.fees[j as usize] == 0 || (v < 0.) != (negative >> j & 1 != 0))
            };

            let (cols, vs) = a.row(i);
            let l = p.row_bounds().lower()[i];
            let h = p.row_bounds().upper()[i];
            let (sign, mut rhs) = if l == f64::NEG_INFINITY {
                (1., h)
            } else {
                (-1., -l)
            };

            // Common row units can leave a fractional capacity.
            // Every term below must have integer activity, so floor
            // the upper side before any complement shifts it.
            rhs = rhs.floor();

            if l.is_finite() && h.is_finite()
                || rhs.abs() > 65535.
                || !cols
                    .iter()
                    .zip(vs)
                    .any(|(&j, &v)| purchase(j, sign * v) && self.fees[j as usize] > 0)
            {
                self.rules[self.count] = Rule::read(p, i, |j| {
                    self.involved[j] |= 1u128 << self.count;
                    j
                })?;
                self.count += 1;
                continue;
            }

            let mut width = 1;
            let mut sellers = 0;

            for (&j, &v) in cols.iter().zip(vs) {
                if v.fract() != 0. || v == 0. || v.abs() > 65535. {
                    return None;
                }
                let sell = purchase(j, sign * v);
                let bit = 1u128 << j;
                let reverse = (sign * v < 0.) != sell;

                if reverse {
                    self.reversed |= bit;
                    rhs -= sign * v * p.var_bounds().upper()[j as usize];
                } else {
                    forward |= bit;
                }
                if sell {
                    self.supply |= bit;
                    sellers += 1;
                } else {
                    width += v.abs() as i32;
                    terms += 1;
                }
            }

            if rhs.abs() > 65535. {
                return None;
            }
            let width = (width - rhs as i32).max(1) as usize;
            cells += width * sellers;

            if cells > CELLS {
                return None;
            }

            self.loads[i] = Load::new(-(rhs as i32), width);
        }

        // A decision that both consumes and releases capacity has two
        // positive loads, one for each possible value. Give the negative
        // occurrences a separate bit and require exactly one of the two.
        self.mixed = self.reversed & forward;
        self.reversed &= !self.mixed;
        let extra = self.mixed.count_ones() as usize;

        if terms == 0
            || self.count + extra == 0
            || p.num_vars() + extra > N
            || self.count + extra > N
        {
            return None;
        }

        for rule in &mut self.rules[..self.count] {
            rule.reverse(self.reversed);
        }
        let mut mixed = self.mixed;

        for k in p.num_vars()..p.num_vars() + extra {
            let j = mixed.trailing_zeros() as usize;
            mixed &= mixed - 1;
            self.rules[self.count] = Rule {
                positive: 1u128 << j | 1u128 << k,
                negative: 0,
                lower: 1,
                upper: 1,
            };
            let row = 1u128 << self.count;
            self.involved[j] |= row;
            self.involved[k] = row;
            self.count += 1;
        }
        self.reversed |= negative & !any;
        self.discount = (negative ^ self.reversed) & !self.supply;

        for (j, &hi) in p.var_bounds().upper().iter().enumerate() {
            if (any & !self.supply) >> j & 1 != 0 && hi != 1. {
                return None;
            }
            if self.fees[j] == 0 {
                self.discount &= !(1u128 << j);
            }
        }

        Some((cells, terms))
    }

    fn prepare(
        &mut self,
        p: &Problem,
        cells: usize,
        terms: usize,
        stop: &dyn Fn() -> bool,
    ) -> Option<u32> {
        self.uses.reserve_exact(terms);
        self.prices.reserve_exact(cells);

        let mut start = 0u32;

        for (i, load) in self.loads[..p.num_rows()].iter_mut().enumerate() {
            if load.width == 0 {
                continue;
            }

            if stop() {
                return None;
            }

            let opposite = p.row_bounds().lower()[i].is_finite();
            load.build(p, i, &mut self.prices, |j, units, negative| {
                if self.supply >> j & 1 != 0 {
                    return Some(self.fees[j]);
                }
                // Extra bits follow the original columns in increasing
                // order of the column they complement.
                let j = if (self.mixed >> j) & 1 != 0 && negative != opposite {
                    p.num_vars() + (self.mixed & ((1u128 << j) - 1)).count_ones() as usize
                } else {
                    j
                };
                self.uses.push(Use {
                    resource: i as u8,
                    units,
                    prev: self.head[j],
                });
                self.head[j] = self.uses.len() as u16;
                None
            });
            start = start.saturating_add(load.price(&self.prices));
        }

        (start < INF).then_some(start)
    }

    fn apply(&mut self, j: usize, add: bool) -> u32 {
        let mut k = self.head[j];
        let mut delta = if self.discount >> j & 1 == 0 {
            self.fees[j]
        } else {
            0
        };

        while k != 0 {
            let change = &self.uses[k as usize - 1];
            let load = &mut self.loads[change.resource as usize];

            if add {
                let prior = load.price(&self.prices);
                load.net += i32::from(change.units);
                delta = delta.saturating_add(load.price(&self.prices) - prior);
            } else {
                load.net -= i32::from(change.units);
            }

            k = change.prev;
        }
        delta
    }

    fn search(
        &mut self,
        x: u128,
        mut available: u128,
        mut cost: u32,
        mut inspect: u128,
        stop: &dyn Fn() -> bool,
    ) -> Option<()> {
        if self.left == 0 || self.left.is_multiple_of(64) && stop() {
            return None;
        }
        self.left -= 1;
        let mut candidates = 0;
        let mut branches = i32::MAX;
        let mut unsatisfied = 0_u128;

        // A violated count short by d needs at least d of its m
        // remaining helpful columns. Partition all completions by
        // the first one selected. Only m-d+1 positions can be first.
        while inspect != 0 {
            let i = inspect.trailing_zeros() as usize;
            inspect &= inspect - 1;
            let (bits, need) = self.rules[i].missing(x);

            if need > 0 {
                unsatisfied |= 1u128 << i;
                let columns = bits & available;
                let ways = columns.count_ones() as i32 - need + 1;

                if ways <= 0 {
                    return Some(());
                }

                if ways < branches {
                    candidates = columns;
                    branches = ways;
                }
            }
        }

        if candidates == 0 {
            // Leaving every undecided bit off is feasible. A cheaper
            // superset must include a remaining subsidized choice.
            candidates = self.discount & available;
            let mut value = cost;
            let mut left = candidates;

            while left != 0 {
                value = value.saturating_add(self.fees[left.trailing_zeros() as usize]);
                left &= left - 1;
            }
            if value < self.best {
                self.best = value;
                self.choice = x;
            }

            branches = candidates.count_ones() as i32;
        }
        for _ in 0..branches {
            if cost >= self.best {
                break;
            }

            let j = candidates.trailing_zeros() as usize;
            let bit = 1u128 << j;
            available ^= bit;
            candidates ^= bit;
            let value = cost.saturating_add(self.apply(j, true));

            if value < self.best {
                // Any previously satisfied row away from j still holds.
                self.search(
                    x | bit,
                    available,
                    value,
                    unsatisfied | self.involved[j],
                    stop,
                )?;
            }
            self.apply(j, false);

            if self.discount & bit != 0 {
                cost = cost.saturating_add(self.fees[j]);
            }
        }
        Some(())
    }

    fn point(&mut self, p: &Problem) -> Option<Vec<f64>> {
        let mut x = vec![0.; p.num_vars()];

        let mut chosen = self.choice;

        while chosen != 0 {
            let j = chosen.trailing_zeros() as usize;
            chosen &= chosen - 1;

            if let Some(v) = x.get_mut(j) {
                *v = 1.;
            }
            self.apply(j, true);
        }

        for (i, load) in self.loads[..p.num_rows()].iter().enumerate() {
            load.recover(p, i, &self.prices, &mut x, |j| {
                (self.supply >> j & 1 != 0).then_some(self.fees[j])
            })?;
        }

        for (j, v) in x.iter_mut().enumerate() {
            if self.reversed >> j & 1 != 0 {
                *v = p.var_bounds().upper()[j] - *v;
            }
        }

        Some(x)
    }
}

pub(super) fn solve(
    p: &Problem,
    ids: &[usize],
    limit: u64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = p.num_vars();

    if ids.len() != n
        || n < 2
        || p.num_rows() < 2
        || limit == 0
        || p.quadratic().is_some()
        || !p.cones().is_empty()
        || stop()
    {
        return None;
    }

    if n > N || p.num_rows() > N {
        return groups::solve(p, ids, limit, &stop);
    }

    // Start at the cheapest endpoint of every variable. A choice
    // with a discount pays for exclusion, all other decisions pay
    // for inclusion. Only exact integer prices enter the tables.
    let sign = p.sense().sign();
    let tick = units::price_tick(p)?;
    let mut base = p.offset() / tick;
    let bound = (1_u64 << 50) as f64;

    if base.abs() > bound {
        return None;
    }

    let mut fees = [0u32; N];
    let mut negative = 0;

    for (j, (&c, fee)) in p.objective().iter().zip(&mut fees).enumerate() {
        let h = p.var_bounds().upper()[j];
        let v = sign * c / tick;

        if p.var_bounds().lower()[j] != 0.
            || h.fract() != 0.
            || h > 65535.
            || v.fract() != 0.
            || v.abs() >= f64::from(INF)
        {
            return None;
        }
        if v < 0. {
            negative |= 1u128 << j;
            // Each product is below 2^48 and the prior integer is
            // bounded by 2^50, so the sum stays exact.
            base += sign * v * h;

            if base.abs() > bound {
                return None;
            }
        }

        *fee = v.abs() as u32;
    }

    let mut orders = Orders::new(fees, limit);
    let Some((cells, terms)) = orders.read(p, negative) else {
        return groups::solve(p, ids, limit, &stop);
    };
    let initial = orders.prepare(p, cells, terms, &stop)?;
    let inspect = u128::MAX >> (N - orders.count);
    orders.search(0, !orders.supply, initial, inspect, &stop)?;

    if orders.best == INF || stop() {
        return None;
    }
    let x = orders.point(p)?;
    let answer = candidate(p, x, ids, 0.)?;
    (answer.objective == (base + sign * f64::from(orders.best)) * tick).then_some(answer)
}

// A heuristic for the starting basis and cut order only. Demand
// is carried by zero-cost bits and paid quantities cover its load.
// Coupled designs also constrain purchases across resources.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Network {
    Independent,
    Coupled,
}

pub(super) fn network(p: &Problem) -> Option<Network> {
    let c = p.objective();
    let mut users = 0;

    for (j, &v) in c.iter().enumerate() {
        if v * p.sense().sign() < 0. || p.var_bounds().lower()[j] != 0. {
            return None;
        }
        if v == 0. {
            if p.var_bounds().upper()[j] != 1. {
                return None;
            }

            users += 1;
        }
    }
    if users == 0 || users == c.len() {
        return None;
    }

    let b = p.row_bounds();
    let mut covered = 0;
    let mut balance = false;
    let mut network = Network::Independent;
    let mut caps = 0;

    for i in 0..p.num_rows() {
        let (cols, vs) = p.constraints().row(i);
        let l = b.lower()[i];
        let h = b.upper()[i];
        let bits = cols.iter().filter(|&&j| c[j as usize] == 0.).count();

        if bits == cols.len() {
            balance |= l == h && !cols.is_empty() && vs.iter().all(|v| v.abs() == 1.);
        } else if bits == 0 {
            network = Network::Coupled;
        } else if (l == 0. && h == f64::INFINITY || h == 0. && l == f64::NEG_INFINITY)
            && cols
                .iter()
                .zip(vs)
                .all(|(&j, &v)| (c[j as usize] == 0.) == ((v > 0.) == (h == 0.)))
        {
            caps += 1;
            covered += bits;
        }
    }

    (covered >= users && balance && caps > 1).then_some(network)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn bounded_offers_match_enumeration_including_excess_supply() {
        for a in 0..=17 {
            for b in 0..=9 {
                let mut price = [INF; 80];
                price[0] = 0;
                offer(&mut price, 3, 7, a);
                offer(&mut price, 8, 17, b);

                for (d, &v) in price.iter().enumerate() {
                    let mut expected = INF;

                    for x in 0..=a {
                        for y in 0..=b {
                            if x * 3 + y * 8 >= d {
                                expected = expected.min((7 * x + 17 * y) as u32);
                            }
                        }
                    }
                    assert_eq!(v, expected, "demand {d}, bounds {a} and {b}");
                }
            }
        }

        let mut price = [0, INF, INF, INF];
        offer(&mut price, 1, INF - 1, 3);
        assert_eq!(price, [0, INF - 1, INF, INF]);
        offer(&mut price, 2, 0, 1);
        assert_eq!(price, [0, 0, 0, INF - 1]);
    }

    #[test]
    fn signed_counts_and_reversed_offers_match_explicit_choices_and_quantities() {
        let mut state = 3u32;
        let mut draw = |n| {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            (state >> 8) % n
        };

        for seed in 0..512 {
            let count = 1 + draw(5);
            let mut rows = [[0.; 11]; 5];
            let mut lo = [0.; 5];
            let mut hi = [0.; 5];
            let mut price = [0.; 11];
            let mut upper = [1.; 11];
            let mut best = f64::INFINITY;

            for j in 0..6 {
                price[j] = (f64::from(draw(17)) - 9.) / 8.;
                rows[0][j] = 1.;
                rows[1][j] = f64::from(draw(3)) - 1.;
                rows[2][j] = f64::from(draw(3)) - 1.;

                for r in &mut rows[3..] {
                    r[j] = 1. + f64::from(draw(5));

                    // Repeat with signed loads. One decision can release
                    // capacity at one resource and consume it at another.
                    if seed >= 256 && draw(2) != 0 {
                        r[j] = -r[j];
                    }
                }
            }

            lo[0] = f64::from(count) - 0.25;
            hi[0] = f64::from(count) + 0.75;

            for i in 1..3 {
                let target: f64 = rows[i][..count as usize].iter().sum();
                lo[i] = target - f64::from(draw(3));
                hi[i] = target + f64::from(draw(3));
            }
            for i in 0..2 {
                let j = 6 + 2 * i;
                rows[3 + i][j] = -2.;
                rows[3 + i][j + 1] = -6.;
                upper[j] = 5.;
                upper[j + 1] = 4.;
                price[j] = f64::from(draw(9)) / 8.;
                price[j + 1] = (1. + f64::from(draw(19))) / 8.;
                lo[3 + i] = f64::NEG_INFINITY;
                hi[3 + i] = f64::from(draw(7)) - 3.;
            }
            // An unused credit must also be set to its best endpoint.
            price[10] = -2.;
            upper[10] = 3.;

            for mask in 0..64u32 {
                if mask.count_ones() != count {
                    continue;
                }

                let sum = |row: &[f64]| {
                    (0..6)
                        .filter(|j| mask >> j & 1 != 0)
                        .map(|j| row[j])
                        .sum::<f64>()
                };

                if (1..3).any(|i| !(lo[i]..=hi[i]).contains(&sum(&rows[i]))) {
                    continue;
                }

                let mut cost = sum(&price) + upper[10] * price[10];

                for i in 0..2 {
                    let load = sum(&rows[3 + i]) - hi[3 + i];
                    let j = 6 + 2 * i;
                    let mut paid = f64::INFINITY;

                    for a in 0..=5 {
                        for b in 0..=4 {
                            if f64::from(a * 2 + b * 6) >= load {
                                paid =
                                    paid.min(price[j] * f64::from(a) + price[j + 1] * f64::from(b));
                            }
                        }
                    }
                    cost += paid;
                }
                best = best.min(cost);
            }

            let mut offset = 1.25;
            let sign = if seed % 2 == 0 { 1. } else { -1. };

            for j in 0..11 {
                if draw(2) != 0 {
                    for i in 0..5 {
                        let shift = rows[i][j] * upper[j];
                        lo[i] -= shift;
                        hi[i] -= shift;
                        rows[i][j] *= -1.;
                    }

                    offset += price[j] * upper[j];
                    price[j] *= -1.;
                }
                price[j] *= sign;
            }

            let mut terms = Vec::new();

            for (i, row) in rows.iter().enumerate() {
                let reverse = draw(2) != 0;

                if reverse {
                    (lo[i], hi[i]) = (-hi[i], -lo[i]);
                }
                for (j, &v) in row.iter().enumerate() {
                    if v != 0. {
                        terms.push((i, j, if reverse { -v } else { v }));
                    }
                }
            }

            let make = if sign > 0. {
                Problem::minimize
            } else {
                Problem::maximize
            };

            let p = make(
                price.to_vec(),
                Csr::from_triplets(5, 11, terms).unwrap(),
                Bounds::new(lo.to_vec(), hi.to_vec()).unwrap(),
                Bounds::new(vec![0.; 11], upper.to_vec()).unwrap(),
            )
            .unwrap()
            .with_offset(sign * offset)
            .unwrap();

            let point = solve(&p, &(0..11).collect::<Vec<_>>(), VISITS, || false)
                .unwrap_or_else(|| panic!("seed {seed}"));
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, sign * (best + 1.25), "seed {seed}");
        }
    }

    #[test]
    fn the_last_bit_of_each_mask_can_be_required() {
        let terms = (0..127)
            .map(|i| (i, 127, 1.))
            .chain([(127, 127, 3.), (127, 0, -2.)]);

        let mut costs = vec![0.; 128];
        costs[0] = 1.;
        let mut lower = vec![1.; 128];
        lower[127] = f64::NEG_INFINITY;
        let mut hi = vec![1.; 128];
        hi[127] = 0.;
        let mut upper = vec![1.; 128];
        upper[0] = 2.;
        let p = Problem::minimize(
            costs,
            Csr::from_triplets(128, 128, terms).unwrap(),
            Bounds::new(lower, hi).unwrap(),
            Bounds::new(vec![0.; 128], upper).unwrap(),
        )
        .unwrap();
        let point = solve(&p, &(0..128).collect::<Vec<_>>(), 2, || false).unwrap();
        assert_eq!((point.x[0], point.x[127]), (2., 1.));
    }

    #[test]
    fn a_fractional_deficit_is_rounded_before_reversing_a_demand_bit() {
        for (rhs, price) in [(0., 0.), (-f64::EPSILON, 1.), (-0.75, 1.), (-1.25, 2.)] {
            // The first row fixes x=0. Subtracting epsilon after
            // complementing 64*x could round away the shortage.
            let p = Problem::minimize(
                vec![0., 1.],
                Csr::from_triplets(2, 2, [(0, 0, 1.), (1, 0, -64.), (1, 1, -1.)]).unwrap(),
                Bounds::new(vec![0., f64::NEG_INFINITY], vec![0., rhs]).unwrap(),
                Bounds::new(vec![0., 0.], vec![1., 3.]).unwrap(),
            )
            .unwrap();
            let point = solve(&p, &[0, 1], VISITS, || false).unwrap();
            assert_eq!(point.objective, price);
        }
    }

    #[test]
    fn incomplete_tables_or_search_never_claim_a_proof() {
        // The second feasible choice is cheaper than the first.
        let make = |load, fee, bound| {
            Problem::minimize(
                vec![0., 0., fee],
                Csr::from_triplets(
                    2,
                    3,
                    [
                        (0, 0, 1.),
                        (0, 1, 1.),
                        (1, 0, load),
                        (1, 1, 2.),
                        (1, 2, -1.),
                    ],
                )
                .unwrap(),
                Bounds::new(vec![1., f64::NEG_INFINITY], vec![1., 0.]).unwrap(),
                Bounds::new(vec![0.; 3], vec![bound, 1., 4.]).unwrap(),
            )
            .unwrap()
        };

        let ids = [0, 1, 2];
        let p = make(3., 1., 1.);
        assert_eq!(solve(&p, &ids, 3, || false).unwrap().objective, 2.);
        assert!(solve(&p, &ids, 2, || false).is_none());
        let calls = std::cell::Cell::new(0);
        assert!(
            solve(&p, &ids, 3, || {
                calls.set(calls.get() + 1);
                calls.get() >= 3
            })
            .is_none()
        );
        assert!(solve(&p, &ids[..2], VISITS, || false).is_none());

        for other in [
            make(17000., 1., 1.),
            make(1.5, 1., 1.),
            make(3., f64::from(INF - 1), 1.),
            make(3., 1., 2.),
        ] {
            assert!(solve(&other, &ids, VISITS, || false).is_none());
        }
    }

    #[test]
    fn a_choice_can_use_one_resource_and_release_another() {
        // With x=1 buy two units from the first seller. With x=0
        // buy two from the second. Test the final spare bit and the
        // fallback when a complementary bit would exceed the mask.
        for n in [3, N - 1, N] {
            for (force, price) in [(None, 1.), (None, 3.), (Some(0.), 1.), (Some(1.), 3.)] {
                let mut terms = vec![(0, 0, 2.), (0, 1, -1.), (1, 0, 2.), (1, 2, 1.)];
                let mut lo = vec![f64::NEG_INFINITY, 2.];
                let mut hi = vec![0., f64::INFINITY];

                if let Some(value) = force {
                    terms.push((2, 0, 1.));
                    lo.push(value);
                    hi.push(value);
                }

                let mut prices = vec![0.; n];
                prices[1] = price;
                prices[2] = 2.;

                let mut upper = vec![1.; n];
                upper[1..3].fill(2.);
                let p = Problem::minimize(
                    prices,
                    Csr::from_triplets(lo.len(), n, terms).unwrap(),
                    Bounds::new(lo, hi).unwrap(),
                    Bounds::new(vec![0.; n], upper).unwrap(),
                )
                .unwrap();

                let ids = (0..n).collect::<Vec<_>>();
                let point = solve(&p, &ids, VISITS, || false);

                if n == N {
                    assert!(point.is_none());
                    continue;
                }

                let point = point.unwrap();
                let x = force.unwrap_or(if price < 2. { 1. } else { 0. });
                assert_eq!(&point.x[..3], &[x, 2. * x, 2. * (1. - x)]);
                assert_eq!(point.violation, 0.);
                assert_eq!(point.objective, price * 2. * x + 4. * (1. - x));
            }
        }
    }
}
