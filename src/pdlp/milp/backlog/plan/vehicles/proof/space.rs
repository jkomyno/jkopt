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

mod daily;
mod horizon;
mod layout;
mod profile;

use super::super::super::{activate, read::small};
use super::super::{Incumbent, NONE, Orders, Problem, candidate};
use super::{Class, Customer, Fleet, PERIODS, PRODUCTS, Trucks};
use layout::Layout;

const WIDTH: usize = 8192;
// Product histories are linear in the number of vehicles. Only the
// table joining disjoint subsets needs a smaller limit.
const VEHICLES: usize = 3 * PERIODS;
const SUBSET_BITS: usize = 12;
const WORK: usize = 8_000_000;

// One load key per product and state. The first is the total load
// for the customer, followed by the individual loads of all but
// the last product. Feasible indices add without carrying, so
// subtraction recovers the missing product exactly.
struct Trace(Vec<u16>);

struct Table<'a> {
    profit: &'a mut [i64],
    value: &'a mut [i64],
    load: Vec<u64>,
    choices: Vec<u16>,
    left: usize,
}

impl Table<'_> {
    fn fill(
        &mut self,
        f: &Fleet,
        layout: &Layout,
        g: &Class,
        stop: &dyn Fn() -> bool,
    ) -> Option<Trace> {
        let width = layout.width;
        let count = g.customers.iter().map(|c| c.count).sum::<usize>();
        let mut path = Trace(vec![0; count * width]);
        let mut records = path.0.as_mut_slice();
        let mut states = 1;

        layout.coded(&mut self.load);
        self.profit[..width].fill(-1);
        self.profit[0] = 0;

        for c in &g.customers {
            if stop() {
                return None;
            }

            let (current, rest) = records.split_at_mut(c.count * width);
            let (step, split) = current.split_at_mut(width);
            records = rest;

            // Clear just the loads reached by the previous customer.
            for j in self.choices.drain(..) {
                self.value[j as usize] = 0;
            }
            profile::Visits::list(f, layout, c, self, split, stop)?;

            if self.choices.is_empty() {
                continue;
            }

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
                    let j = j as usize;

                    if (free - self.load[j]) & layout.high != layout.high {
                        continue;
                    }
                    let next = k + j;
                    let score = old + self.value[j];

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
        let mut keys = [0; 32];
        let mut end = self.0.len();

        for c in g.customers.iter().rev() {
            end -= c.count * width;
            let code = self.0[end + state] as usize;
            let mut last = code;
            state -= code;
            let group = &f.groups[c.group];

            for j in 0..c.count {
                let key = if j + 1 == c.count {
                    last
                } else {
                    let part = self.0[end + (j + 1) * width + code] as usize;
                    last -= part;
                    part
                };
                keys[group.streams[j]] = key;
            }
        }

        layout.lift(g, f, x, scale, |v, k| layout.slots[v].quantity(keys[k]));
    }
}

impl Layout {
    fn lift(
        &self,
        g: &Class,
        f: &Fleet,
        x: &mut [f64],
        scale: i64,
        quantity: impl Fn(usize, usize) -> usize,
    ) {
        let factor = self.step * (scale / self.units);
        let mut delivered = [0i64; PERIODS];

        for c in &g.customers {
            let group = &f.groups[c.group];

            for (j, &k) in group.streams[..c.count].iter().enumerate() {
                let mut sent = 0;

                for (v, slot) in self.slots[..self.n].iter().enumerate() {
                    let amount = quantity(v, k) as i64 * factor;
                    let t = slot.day;
                    let stop = &f.stops[c.stops[t][slot.id] as usize];
                    x[stop.columns[j] as usize] = amount as f64;
                    sent += amount;
                    delivered[t] += amount;
                    let b = &f.balances[t * f.n + k];
                    x[b.column] = (b.amount as i64 * scale - sent) as f64;
                }
            }
        }

        let mut total = 0;
        let pools = f.stocks.len() / f.days;

        for (t, &q) in delivered.iter().enumerate().take(f.days) {
            total += q;
            let s = &f.stocks[t * pools + self.pool];

            if s.column != NONE {
                x[s.column] = (s.available * scale - total) as f64;
            }
        }
    }
}

// A small number of products can also make the dated table
// cheaper when either orientation fits. Switch only if *both*
// full histories together would be smaller than one table of
// the vehicle loads. Stop counting as soon as they cannot fit.
fn prefer_products(f: &Fleet, data: &Trucks, layouts: [&Layout; 2]) -> bool {
    let mut remaining = layouts[0].width.max(layouts[1].width) / (layouts[0].n + 1);

    for (g, l) in data.classes.iter().zip(layouts) {
        let mut states = 1;

        for c in &g.customers {
            for &k in &f.groups[c.group].streams[..c.count] {
                let b = &f.balances[(f.days - 1) * f.n + k];
                let limit = l.ticks(b.amount as i64).min(l.stock[f.days - 1]);

                if limit >= (remaining / states) as i64 {
                    return false;
                }
                states *= limit as usize + 1;
            }
        }
        remaining -= states;
    }
    true
}

fn allocate(f: &Fleet, data: &Trucks, x: &mut [f64], stop: &dyn Fn() -> bool) -> Option<i64> {
    let [a, b] = &data.classes;
    let mut left = Layout::read(f, data, a)?;
    let mut right = Layout::read(f, data, b)?;

    if data.scale == 0 || left.pool == right.pool {
        return None;
    }
    if left.n > SUBSET_BITS
        || left.index().is_none()
        || right.index().is_none()
        || prefer_products(f, data, [&left, &right])
    {
        return horizon::allocate(f, data, [&left, &right], x, stop);
    }
    by_vehicle(f, data, &left, &right, x, stop)
}

fn by_vehicle(
    f: &Fleet,
    data: &Trucks,
    left: &Layout,
    right: &Layout,
    x: &mut [f64],
    stop: &dyn Fn() -> bool,
) -> Option<i64> {
    let [a, b] = &data.classes;
    let width = left.width.max(right.width);
    let mut costs = vec![0; 2 * width];
    let (profit, value) = costs.split_at_mut(width);
    let mut table = Table {
        profit,
        value,
        load: vec![0; width],
        choices: Vec::with_capacity(width.saturating_sub(1).min(128)),
        left: WORK,
    };
    let right_path = table.fill(f, right, b, stop)?;

    let mut best = vec![(0i64, 0usize); 1 << right.n];
    let full = best.len() - 1;
    let factor = data.scale / right.units;

    for (i, &v) in table.profit[..right.width].iter().enumerate() {
        if v > 0 {
            let k = right.used(table.load[i]);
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

    let left_path = table.fill(f, left, a, stop)?;
    let factor = data.scale / left.units;
    let mut winner = (0, 0, 0);

    for (i, &v) in table.profit[..left.width].iter().enumerate() {
        if v >= 0 {
            let (other, j) = best[full ^ left.used(table.load[i])];
            winner = winner.max((v * factor + other, i, j));
        }
    }
    left_path.lift(a, left, f, winner.1, x, data.scale);
    right_path.lift(b, right, f, winner.2, x, data.scale);

    Some((a.base + b.base) * data.scale - winner.0)
}

pub(in crate::pdlp::milp::backlog::plan) fn solve(
    p: &Problem,
    ids: &[usize],
    o: &Orders,
    tolerance: f64,
    stop: &dyn Fn() -> bool,
) -> Option<Incumbent> {
    let f = Fleet::from_orders(p, o, false)?;
    let data = Trucks::read(&f)?;

    if data.scale == 0 {
        return None;
    }

    let mut x = vec![0.; p.num_vars()];
    let bill =
        daily::schedule(&f, &data, &mut x, stop).or_else(|| allocate(&f, &data, &mut x, stop))?;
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
                let mut slots = Layout::read(&f, &data, side).unwrap();
                slots.index().unwrap();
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
                            let used = slots.slots[..slots.n]
                                .iter()
                                .enumerate()
                                .filter(|(_, s)| s.quantity(i + j) > 0)
                                .fold(0, |set, (k, _)| set | 1 << k);
                            assert_eq!(slots.used(packed[i + j]), used);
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
    fn scaling_all_flows_preserves_table_dimensions_and_charges() {
        for seed in 0..64 {
            let (mut f, n) = input(seed);
            let d = Trucks::read(&f).unwrap();
            let original = d
                .classes
                .each_ref()
                .map(|g| Layout::read(&f, &d, g).unwrap());

            let mut x = vec![0.; n];
            let bill = allocate(&f, &d, &mut x, &|| false).unwrap();
            let q = [101, 48, 71][seed % 3];

            for b in &mut f.balances {
                b.amount *= q as usize;
            }

            for s in &mut f.stocks {
                s.available *= q;
            }

            for v in &mut f.vehicles {
                v.free *= q;
            }

            for s in &mut f.stops {
                s.fee *= q;
            }

            let scaled = Trucks::read(&f).unwrap();
            let sides = scaled
                .classes
                .each_ref()
                .map(|g| Layout::read(&f, &scaled, g).unwrap());

            for (a, b) in original.iter().zip(&sides) {
                assert_eq!(a.stock, b.stock);

                for (u, v) in a.slots.iter().zip(&b.slots) {
                    assert_eq!(u.capacity, v.capacity);
                }
            }

            let mut y = vec![0.; n];
            assert_eq!(allocate(&f, &scaled, &mut y, &|| false), Some(q * bill));
            assert!(x.iter().zip(&y).all(|(&a, &b)| b == a * q as f64));
            assert_eq!(
                horizon::allocate(&f, &scaled, sides.each_ref(), &mut y, &|| false),
                Some(q * bill)
            );
        }
    }

    #[test]
    fn disjoint_vehicle_plans_match_joint_volume_tables() {
        for seed in 0..192 {
            let (mut f, n) = input(seed % 64);

            // Exercise exact bounds and compressed bounds with many
            // discarded low bits. Prices stay integral.
            for (i, b) in f.balances.iter_mut().enumerate() {
                b.penalty *= [1, 4117, 1_000_003][seed / 64] + (i * 163 + seed) as i64 % 7;
            }
            let d = Trucks::read(&f).unwrap();
            let mut layouts = d
                .classes
                .each_ref()
                .map(|g| Layout::read(&f, &d, g).unwrap());

            let mut x = vec![0.; n];

            let mut y = vec![0.; n];

            for l in &mut layouts {
                l.index().unwrap();
            }

            let expected = by_vehicle(&f, &d, &layouts[0], &layouts[1], &mut x, &|| false).unwrap();
            let lift = horizon::allocate(&f, &d, layouts.each_ref(), &mut y, &|| false);
            assert_eq!(lift, Some(expected));
            assert!(horizon::allocate(&f, &d, layouts.each_ref(), &mut y, &|| true).is_none());
        }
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
