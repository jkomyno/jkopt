//! Small vehicle capacities and divisible cargo.
//!
//! Require a single inventory pool per class and a constant volume
//! per unit from that pool. With visits and modes fixed, supplies
//! flow through dated stock and vehicle nodes into order chains.
//! Unserved quantities carry to the next date. All capacities are
//! integral in common volume units, so this relaxation has an
//! optimum at integer volumes, including fractions of an item.
//!
//! Process customers independently in each class. The occupied space
//! on each vehicle determines all remaining capacities and cumulative
//! stock. Across classes only the set of occupied vehicles matters.
//! Recheck the lifted assignment on all input rows before accepting it.

mod layout;
mod profile;

use super::super::super::{activate, read::small};
use super::super::{Incumbent, NONE, Orders, Problem, candidate};
use super::{CLIENTS, Class, Customer, Fleet, PERIODS, PRODUCTS, Trucks};
use layout::Layout;

const WIDTH: usize = 8192;
const VEHICLES: usize = 12;
const WORK: usize = 8_000_000;

struct Trace {
    step: Vec<u16>,
    split: Vec<[u16; PRODUCTS]>,
    offset: [usize; CLIENTS],
}

struct Table {
    profit: Vec<i64>,
    value: Vec<i64>,
    load: Vec<u64>,
    choices: Vec<usize>,
    left: usize,
}

impl Table {
    fn new(width: usize) -> Self {
        Self {
            profit: vec![-1; width],
            value: vec![0; width],
            load: vec![0; width],
            choices: Vec::new(),
            left: WORK,
        }
    }

    fn fill(
        &mut self,
        f: &Fleet,
        layout: &Layout,
        g: &Class,
        stop: &dyn Fn() -> bool,
    ) -> Option<Trace> {
        let width = layout.width;
        let mut path = Trace {
            step: vec![0; g.customers.len() * width],
            split: Vec::new(),
            offset: [0; CLIENTS],
        };
        let split = g.customers.iter().filter(|c| c.count > 1).count();
        path.split.reserve_exact(split * width);
        let mut states = 1;
        layout.coded(&mut self.load);
        self.profit[..width].fill(-1);
        self.profit[0] = 0;
        for (i, c) in g.customers.iter().enumerate() {
            if stop() {
                return None;
            }
            let offset = path.split.len();
            path.offset[i] = offset;
            if c.count > 1 {
                path.split.resize(offset + width, [0; PRODUCTS]);
            }
            let values = &mut self.value[..width];
            profile::Visits::list(
                f,
                layout,
                c,
                values,
                &mut path.split[offset..],
                &mut self.left,
                stop,
            )?;
            self.choices.clear();
            self.choices.extend((1..width).filter(|&j| values[j] > 0));
            if self.choices.is_empty() {
                continue;
            }
            let step = &mut path.step[i * width..(i + 1) * width];

            // Adding a positive load strictly increases the index.
            // A decreasing scan therefore never serves a customer
            // twice and does not need a second cost table.
            let mut end = states;
            for k in (0..states).rev() {
                let old = self.profit[k];
                if old < 0 {
                    continue;
                }
                self.left = self.left.checked_sub(self.choices.len())?;
                if k.is_multiple_of(256) && stop() {
                    return None;
                }
                let free = layout.room - self.load[k];
                for &j in &self.choices {
                    if (free - self.load[j]) & layout.high != layout.high {
                        continue;
                    }
                    let next = k + j;
                    let score = old + values[j];
                    if score > self.profit[next] {
                        self.profit[next] = score;
                        step[next] = j as u16;
                        end = end.max(next + 1);
                    }
                }
            }
            states = end;
        }
        Some(path)
    }
}

impl Trace {
    fn lift(
        &self,
        g: &Class,
        layout: &Layout,
        f: &Fleet,
        mut state: usize,
        x: &mut [f64],
        scale: i64,
    ) {
        let width = layout.width;
        let factor = scale / layout.units;
        let mut delivered = [0i64; PERIODS];
        for (i, c) in g.customers.iter().enumerate().rev() {
            let code = self.step[i * width + state] as usize;
            state -= code;
            let group = &f.groups[c.group];
            for j in 0..c.count {
                let key = if c.count == 1 || code == 0 {
                    code
                } else {
                    self.split[self.offset[i] + code][j] as usize
                };
                let mut sent = 0;
                for slot in &layout.slots[..layout.n] {
                    let amount = slot.quantity(key) as i64 * factor;
                    let t = slot.day;
                    let stop = &f.stops[c.stops[t][slot.id] as usize];
                    x[stop.columns[j] as usize] = amount as f64;
                    sent += amount;
                    delivered[t] += amount;
                    let b = &f.balances[t * f.n + group.streams[j]];
                    x[b.column] = (b.amount as i64 * scale - sent) as f64;
                }
            }
        }
        let mut total = 0;
        let pools = f.stocks.len() / f.days;
        for (t, &q) in delivered.iter().enumerate().take(f.days) {
            total += q;
            let s = &f.stocks[t * pools + layout.pool];
            if s.column != NONE {
                x[s.column] = (s.available * scale - total) as f64;
            }
        }
    }
}

fn allocate(f: &Fleet, data: &Trucks, x: &mut [f64], stop: &dyn Fn() -> bool) -> Option<i64> {
    let [a, b] = &data.classes;
    let left = Layout::read(f, data, a)?;
    let right = Layout::read(f, data, b)?;
    if data.scale == 0 || left.pool == right.pool {
        return None;
    }
    let mut table = Table::new(left.width.max(right.width));
    let right_path = table.fill(f, &right, b, stop)?;
    let mut best = vec![(0i64, 0usize); 1 << right.n];
    let full = best.len() - 1;
    let factor = data.scale / right.units;
    for (i, &v) in table.profit[..right.width].iter().enumerate() {
        if v > 0 {
            let k = right.used(i);
            best[k] = best[k].max((v * factor, i));
        }
    }
    // A class may use any subset of the vehicles left to it.
    for j in 0..right.n {
        let bit = 1 << j;
        for pair in best.chunks_exact_mut(2 * bit) {
            let (without, with) = pair.split_at_mut(bit);
            for (p, &q) in with.iter_mut().zip(without.iter()) {
                *p = (*p).max(q);
            }
        }
    }
    let left_path = table.fill(f, &left, a, stop)?;
    let factor = data.scale / left.units;
    let mut winner = (0, 0, 0);
    for (i, &v) in table.profit[..left.width].iter().enumerate() {
        if v >= 0 {
            let (other, j) = best[full ^ left.used(i)];
            winner = winner.max((v * factor + other, i, j));
        }
    }
    left_path.lift(a, &left, f, winner.1, x, data.scale);
    right_path.lift(b, &right, f, winner.2, x, data.scale);
    Some((a.base + b.base) * data.scale - winner.0)
}

pub(in crate::pdlp::milp::backlog::plan) fn solve(
    p: &Problem,
    ids: &[usize],
    o: &Orders,
    tolerance: f64,
    stop: &dyn Fn() -> bool,
) -> Option<Incumbent> {
    let f = Fleet::read(p, o)?;
    let data = Trucks::read(&f)?;
    if data.days * 2 > VEHICLES || data.scale == 0 {
        return None;
    }
    let mut x = vec![0.; p.num_vars()];
    let bill = allocate(&f, &data, &mut x, stop)?;
    activate(p, &o.integer, &mut x);
    let sign = p.sense().sign();
    let mut cost = 0i128;
    // Check costs in the integer representation, before dividing
    // continuous coordinates or adding an objective offset.
    for (j, v) in x.iter_mut().enumerate() {
        if *v == 0. {
            continue;
        }
        let mut scaled = *v as i64;
        if o.integer[j] {
            scaled *= data.scale;
        } else {
            *v /= data.scale as f64;
        }
        cost += i128::from(scaled) * i128::from(small(sign * p.objective()[j])?);
    }
    if cost != i128::from(bill) || stop() {
        return None;
    }
    let point = candidate(p, x, ids, tolerance.min(1e-8))?;
    let price = super::lower(bill, data.scale);
    let bound = super::rounding::sum(price, sign * p.offset()).0;
    let delta = sign * point.objective - bound;
    (delta.abs() <= tolerance * point.objective.abs().max(1.)).then_some(point)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::milp::backlog::{read::orders, tests::vehicles};

    fn input(seed: usize) -> (Fleet, usize) {
        let (p, ids, _) = vehicles(5, seed, false, false);
        let o = orders(&p, &ids, false, &|| false).unwrap();
        (Fleet::read(&p, &o).unwrap(), p.num_vars())
    }

    #[test]
    fn guarded_capacity_comparison_matches_every_truck_and_stock() {
        for seed in 0..8 {
            let (f, _) = input(seed);
            let data = Trucks::read(&f).unwrap();
            for side in &data.classes {
                let slots = Layout::read(&f, &data, side).unwrap();
                let mut packed = vec![0; slots.width];
                slots.coded(&mut packed);
                let fits = |x: usize, y: usize| {
                    let mut sum = 0;
                    for s in &slots.slots[..slots.n] {
                        let quantity = s.quantity(x) + s.quantity(y);
                        sum += quantity;
                        if quantity > s.capacity || sum as i64 > slots.stock[s.day] {
                            return false;
                        }
                    }
                    true
                };
                for i in 0..slots.width {
                    if !fits(i, 0) {
                        continue;
                    }
                    for j in 0..slots.width {
                        if !fits(j, 0) {
                            continue;
                        }
                        let matches =
                            (slots.room - packed[i] - packed[j]) & slots.high == slots.high;
                        assert_eq!(fits(i, j), matches);
                        if matches {
                            assert_eq!(packed[i + j], packed[i] + packed[j]);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn a_fraction_of_one_product_can_wait_for_stock() {
        let (mut f, n) = input(3);
        let mut x = vec![0.; n];
        let k = f.groups[0].streams[0];
        let mut delivered = None;
        for (i, b) in f.balances.iter_mut().enumerate() {
            b.amount = usize::from(i % f.n == k);
            b.penalty = if i < f.n { 48 } else { 24 };
        }
        let pools = f.stocks.len() / f.days;
        for (i, s) in f.stocks.iter_mut().enumerate() {
            s.available = if i < pools { 0 } else { 1 };
        }
        for offer in &mut f.stops {
            offer.weight[0] = 3;
            offer.fee = 1;
            f.vehicles[offer.vehicle].free = if offer.day == 0 { 3 } else { 0 };
        }
        for offer in &f.stops[f.groups[0].first..f.groups[0].end] {
            if offer.day == 1 {
                f.vehicles[offer.vehicle].free = 1;
                delivered = Some(offer.columns[0] as usize);
                break;
            }
        }
        let data = Trucks::read(&f).unwrap();
        assert_eq!(data.scale, 3);
        let price = allocate(&f, &data, &mut x, &|| false).unwrap();
        // One third of a unit on the second day saves eight
        // currency units. The earlier, larger truck has no stock.
        assert_eq!(price, 3 * (48 - 8 + 1));
        assert_eq!(x[delivered.unwrap()], 1.);
        assert_eq!(x[f.balances[k].column], 3.);
        assert_eq!(x[f.balances[f.n + k].column], 2.);
    }

    #[test]
    fn charges_and_untouched_rows_are_checked_after_recovery() {
        for seed in 0..64 {
            for fixed in [false, true] {
                let (p, ids, _) = vehicles(5, seed, fixed, false);
                let o = orders(&p, &ids, false, &|| false).unwrap();
                let answer = solve(&p, &ids, &o, 1e-8, &|| false).unwrap();
                assert_eq!(answer.violation, 0.);
                assert!(solve(&p, &ids, &o, 1e-8, &|| true).is_none());
                let (q, ids, _) = vehicles(5, seed, fixed, true);
                let o = orders(&q, &ids, false, &|| false).unwrap();
                assert!(solve(&q, &ids, &o, 1e-8, &|| false).is_none());
            }
        }
    }
}
