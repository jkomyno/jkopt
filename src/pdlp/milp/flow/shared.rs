//! Several inventory paths draw on one production line per period.
//! An order consumes its quantity plus a setup time. For fixed switches
//! the remaining network has line supplies, arcs to product demands and
//! stock arcs to the next period. Integral capacities and demands give
//! an integral optimum even for continuous production and inventory.

use super::super::{Incumbent, Problem, candidate, units::quotient};
use super::{Currency, MilpSolution, Stage, gate_bound};
use crate::Sense;

mod aggregate;
mod orders;
mod price;
mod repair;
mod stock;
mod units;

#[cfg(test)]
mod tests;

const PRODUCTS: usize = 32;
const PERIODS: usize = 64;
const LIMIT: u32 = u16::MAX as u32;

#[derive(Clone, Copy)]
struct Lot {
    stage: Stage,
    time: u32,
}

struct Model {
    // All stages of one product are consecutive, in inventory order.
    lots: Vec<Lot>,
    capacity: Vec<u32>,
}

// The largest identifier is below PRODUCTS * PERIODS. Reserving
// zero for a missing edge keeps both references in four bytes.
#[derive(Clone, Copy, Default)]
struct Link(u16);

impl Link {
    fn get(self) -> Option<u16> {
        self.0.checked_sub(1)
    }

    fn replace(&mut self, value: u16) -> Option<u16> {
        std::mem::replace(self, Self(value + 1)).get()
    }
}

#[derive(Clone, Copy, Default)]
struct Column {
    // Both the switch and its production column point to the same lot.
    lot: Link,
    // Each stock has one producer and at most one consumer.
    defined: bool,
    binary: bool,
    // For stock, the next lot. For production, the capacity
    // row it uses. These roles are mutually exclusive.
    link: Link,
}

impl Model {
    fn read(
        p: &Problem,
        ids: &[usize],
        stop: &impl Fn() -> bool,
    ) -> Option<(Self, Currency, units::Units)> {
        let n = ids.len();
        let periods = p.num_rows().checked_sub(2 * n)?;

        if !(2..=PERIODS).contains(&periods) || !n.is_multiple_of(periods) {
            return None;
        }
        let products = n / periods;
        let vars = p.var_bounds();
        let rows = p.row_bounds();
        let a = p.constraints();

        if !(2..=PRODUCTS).contains(&products)
            || !(3 * n - products..=3 * n).contains(&p.num_vars())
            || p.sense() != Sense::Minimize
            || vars.lower().iter().any(|&v| v != 0.)
            || stop()
        {
            return None;
        }

        if ids.iter().any(|&j| vars.upper()[j] != 1.) {
            return None;
        }

        // Before removing common units, keep original-coordinate
        // objective sums exact. At most 3 n terms, each price at
        // most 2^23 ticks and each quantity at most 2^28/n, give
        // at most 3 * 2^51 ticks plus the bounded currency offset.
        let raw = (1u32 << 28) / n as u32;
        let quantity =
            |v: f64| (v.fract() == 0. && (0.0..=f64::from(raw)).contains(&v)).then_some(v as u32);

        let mut largest = 0;

        let mut cols = vec![Column::default(); p.num_vars()];

        for &j in ids {
            if std::mem::replace(&mut cols[j].binary, true) {
                return None;
            }
        }

        let mut lots = Vec::with_capacity(n);
        let mut lines = [0; PERIODS];
        let mut unused = lines[..periods].iter_mut();

        for i in 0..p.num_rows() {
            if rows.lower()[i] == rows.upper()[i] {
                continue;
            }

            let Some((x, y, limit)) = gate_bound(p, i, |j| cols[j].binary) else {
                *unused.next()? = i;
                continue;
            };

            let index = lots.len() as u16;

            if lots.len() == n
                || cols[x].lot.replace(index).is_some()
                || cols[y].lot.replace(index).is_some()
            {
                return None;
            }

            lots.push(Lot {
                stage: Stage {
                    produce: x as u16,
                    switch: y as u16,
                    stock: None,
                    data: [0, quantity(limit.min(f64::from(raw)))?, 0, 0, 0, 0],
                },
                time: 0,
            });
        }

        if lots.len() != n || unused.len() != 0 || stop() {
            return None;
        }

        let mut roots = [0; PRODUCTS];
        let mut unused = roots[..products].iter_mut();

        for i in 0..p.num_rows() {
            let rhs = rows.lower()[i];

            if rhs != rows.upper()[i] {
                continue;
            }

            // Prior stock + production - closing stock = demand.
            let (js, values) = a.row(i);
            let k = js
                .iter()
                .position(|&j| cols[j as usize].lot.get().is_some())?;

            let x = js[k] as usize;
            let index = cols[x].lot.get()?;
            let stage = &mut lots[usize::from(index)].stage;

            if x != usize::from(stage.produce) || std::mem::replace(&mut cols[x].defined, true) {
                return None;
            }

            let unit = values[k];
            stage.data[0] = quantity(quotient(rhs, unit)?)?;
            let mut start = true;

            for (&j, &v) in js.iter().zip(values) {
                let j = j as usize;

                if j == x {
                    continue;
                }
                let col = &mut cols[j];

                if col.lot.get().is_some() {
                    return None;
                }

                if v == unit && start && col.link.get().is_none() {
                    start = false;
                    col.link.replace(index);
                } else if v == -unit && !col.defined && stage.stock.is_none() {
                    col.defined = true;
                    stage.stock = Some(j as u16);
                    // Nonnegative costs let us discard terminal surplus.
                    // A product's total demand is checked below.
                    stage.data[5] = quantity(vars.upper()[j].min(f64::from(raw)))?;
                } else {
                    return None;
                }
            }

            if start {
                *unused.next()? = index;
            }
        }

        if unused.len() != 0 || cols.iter().any(|slot| !slot.binary && !slot.defined) || stop() {
            return None;
        }

        let mut limits = [0; PERIODS];

        for (t, &i) in lines[..periods].iter().enumerate() {
            let (js, values) = a.row(i);
            let k = js.iter().position(|&j| !cols[j as usize].binary)?;
            let scale = values[k];
            let side = match (rows.lower()[i], rows.upper()[i]) {
                (f64::NEG_INFINITY, hi) if scale > 0. => hi,
                (lo, f64::INFINITY) if scale < 0. => lo,
                _ => return None,
            };
            limits[t] = quantity(quotient(side, scale)?)?;
            largest = largest.max(limits[t]);
            let mut count = 0;

            for (&j, &v) in js.iter().zip(values) {
                let j = j as usize;
                let lot = &mut lots[usize::from(cols[j].lot.get()?)];

                if cols[j].binary {
                    if lot.time != 0 {
                        return None;
                    }
                    lot.time = quantity(quotient(v, scale)?)?;
                    largest = largest.max(lot.time);
                } else {
                    if v != scale || cols[j].link.replace(t as u16).is_some() {
                        return None;
                    }

                    count += 1;
                }
            }

            if count != products
                || js.iter().any(|&j| {
                    let index = cols[j as usize].lot.get().unwrap();
                    let x = usize::from(lots[usize::from(index)].stage.produce);
                    cols[x].link.get() != Some(t as u16)
                })
            {
                return None;
            }
        }

        // Follow stock links, checking that every path uses the same
        // chronological order of line capacities. Consume each lot once.
        let mut prices = Currency::shared(p)?;
        let mut slots = [0; PERIODS];

        for (j, &root) in roots[..products].iter().enumerate() {
            let mut next = Some(root);
            let mut demand = 0;

            for (k, slot) in slots[..periods].iter_mut().enumerate() {
                let lot = &lots[usize::from(next?)];
                let col = &mut cols[usize::from(lot.stage.produce)];
                let t = usize::from(std::mem::take(&mut col.link).get()?);
                // The gate lookup is dead. Store the destination in
                // product order instead of allocating a second table.
                col.lot.replace((j * periods + k) as u16);

                if j == 0 {
                    *slot = t;
                } else if *slot != t {
                    return None;
                }

                demand += lot.stage.data[0];
                next = lot
                    .stage
                    .stock
                    .and_then(|s| cols[usize::from(s)].link.get());
            }

            largest = largest.max(demand);

            if next.is_some() || demand > raw || stop() {
                return None;
            }
        }

        // Each swap puts one lot in its permanent slot. Following
        // all stock chains above established a permutation of 0..n.
        for i in 0..n {
            loop {
                let x = usize::from(lots[i].stage.produce);
                let dest = usize::from(cols[x].lot.get()?);

                if i == dest {
                    break;
                }
                lots.swap(i, dest);
            }
        }

        for path in lots.chunks_exact_mut(periods) {
            prices.costs(path.iter_mut().map(|lot| &mut lot.stage), p)?;
        }

        let capacity = slots[..periods].iter().map(|&t| limits[t]).collect();
        let mut model = Self { lots, capacity };
        model.tighten()?;
        let units = units::Units::reduce(&mut model);
        // Tightening also bounds production by line capacity and
        // stock by remaining demand. All subsequent tables and
        // shortest paths retain their existing 16-bit bounds.
        (largest / units.quantity <= LIMIT).then_some((model, prices, units))
    }

    // Surplus at the end can be removed at its source, so no useful
    // stock exceeds the sum of all outstanding orders. Then work forward
    // reserving setup time and production that cannot come from stock.
    fn tighten(&mut self) -> Option<()> {
        let n = self.capacity.len();
        let m = self.lots.len() / n;

        for path in self.lots.chunks_exact_mut(n) {
            let mut left = 0;

            for step in path.iter_mut().rev() {
                let data = &mut step.stage.data;
                data[5] = data[5].min(left);
                left += data[0];
            }
        }

        let mut stock = [0; PRODUCTS];
        let mut reserved = [0; PRODUCTS];

        for (t, &capacity) in self.capacity.iter().enumerate() {
            let mut room = capacity;

            for j in 0..m {
                let lot = self.at(j, t);
                let need = lot.stage.data[0].saturating_sub(stock[j]);
                reserved[j] = if need > 0 { need + lot.time } else { 0 };
                room = room.checked_sub(reserved[j])?;
            }
            for j in 0..m {
                let lot = &mut self.lots[j * n + t];
                let data = &mut lot.stage.data;
                let available = (room + reserved[j]).saturating_sub(lot.time);
                data[1] = data[1].min(available);
                stock[j] = (stock[j] + data[1]).checked_sub(data[0])?.min(data[5]);
                data[5] = stock[j];
            }
        }
        Some(())
    }

    // Check an integer schedule before overwriting an existing point.
    // The setup at a zero order can always be omitted.
    fn accept(
        &self,
        orders: &[u32],
        allowed: impl std::ops::RangeBounds<i64>,
        x: &mut [f64],
    ) -> Option<i64> {
        if orders.len() != self.lots.len() {
            return None;
        }

        let mut load = [0; PERIODS];
        let n = self.capacity.len();
        let mut cost = 0;

        for (path, quantities) in self.lots.chunks_exact(n).zip(orders.chunks_exact(n)) {
            let mut stock = 0u32;

            for (t, (lot, &q)) in path.iter().zip(quantities).enumerate() {
                let [d, limit, fee, unit, hold, max_stock] = lot.stage.data;
                stock = (stock + q).checked_sub(d)?;

                if q > limit || stock > max_stock {
                    return None;
                }
                if q > 0 {
                    cost += i64::from(fee);
                    load[t] += q + lot.time;
                }
                cost += i64::from(unit) * i64::from(q) + i64::from(hold) * i64::from(stock);
            }
            if stock != 0 {
                return None;
            }
        }

        if !allowed.contains(&cost) || load.iter().zip(&self.capacity).any(|(a, b)| a > b) {
            return None;
        }

        let mut stock = 0;

        for (lot, &q) in self.lots.iter().zip(orders) {
            stock = stock + q - lot.stage.data[0];
            lot.stage.assign(x, q, stock);
        }

        Some(cost)
    }

    fn at(&self, product: usize, t: usize) -> &Lot {
        &self.lots[product * self.capacity.len() + t]
    }
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    result: &mut MilpSolution,
    iteration_limit: u64,
    stop: impl Fn() -> bool,
) -> Option<(f64, Option<Incumbent>)> {
    let (model, prices, units) = Model::read(p, ids, &stop)?;
    let price = |value: i64| {
        let v = value.checked_mul(i64::from(units.price))?;
        (v.unsigned_abs() <= 1 << 52).then(|| prices.value(v))
    };

    let mut x = vec![0.; p.num_vars()];

    if let Some(value) = stock::solve(&model, &mut x, &stop)
        .map(|cost| cost as i64)
        .or_else(|| aggregate::solve(&model, &mut x, &stop))
    {
        units.restore(&model, &mut x);
        let point = candidate(p, x, ids, 0.)?;
        return (point.objective == price(value)?).then_some((point.objective, Some(point)));
    }

    let mut tolls = [0; PERIODS];
    let n = model.capacity.len();
    let (mut bound, proved) = price::lower(&model, &mut tolls[..n], &mut x, &stop);
    let mut best = proved.then_some(bound);

    if proved {
        units.restore(&model, &mut x);
    }
    // A complete stock table can certify a point without an LP.
    // A clipped table can only propose one. Reserve it for gaps
    // left by the two searches that can still prove optimality.
    let clipped = !proved && repair::clipped(&model);
    let cost = |x: &mut [f64]| {
        units.restore(&model, x);
        prices.relative(p.objective_value(x)) / i64::from(units.price)
    };

    if !proved && !clipped {
        let mut trial = tolls;

        if repair::schedule(&model, &mut trial[..n], &mut bound, None, &mut x, &stop) {
            best = Some(cost(&mut x));
        }
    }
    // If every stock row fits, try its exact repair before joint
    // pricing. Clipped paths already tried joint prices in lower.
    if !clipped && best != Some(bound) {
        let mut lower = bound * price::SCALE;
        let found = price::columns::support(&model, &tolls[..n], &mut lower, &mut x, &stop);
        bound = price::rounded(lower);

        if found {
            best = Some(cost(&mut x));
        }
    }
    if best != Some(bound) && orders::improve(&model, &tolls[..n], &mut bound, best, &mut x, &stop)
    {
        best = Some(cost(&mut x));
    }

    // Price one continuous master only while a gap remains. Charge
    // both the initial and final pricing pass, all ratio searches
    // and every basis change, including unsuccessful attempts.
    if best != Some(bound) && iteration_limit.saturating_sub(result.iterations) >= 2 && !stop() {
        result.nodes += 1;
        result.iterations += 2;
        let cells = model.lots.len() * (n + 1) / 2;
        let mut fuel = ((1 << 20) / cells).min(512);

        let point = price::columns::improve(&model, &mut bound, best, &mut x, || {
            if fuel == 0 || result.iterations >= iteration_limit || stop() {
                return false;
            }
            fuel -= 1;
            result.iterations += 1;
            true
        });
        if let Some(value) = point {
            best = Some(value);
            units.restore(&model, &mut x);
        }
    }
    if clipped
        && best != Some(bound)
        && repair::schedule(&model, &mut tolls[..n], &mut bound, best, &mut x, &stop)
    {
        best = Some(cost(&mut x));
    }
    let lower = price(bound)?;
    let point = if best.is_some() {
        let point = candidate(p, x, ids, 0.)?;

        if lower > point.objective {
            return None;
        }
        Some(point)
    } else {
        None
    };
    Some((lower, point))
}
