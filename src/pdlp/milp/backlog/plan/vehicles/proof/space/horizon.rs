//! When capacities over the entire horizon are expensive to tabulate,
//! use a coordinate per product instead. At a fixed set of available
//! vehicles a class needs only cumulative deliveries. They determine
//! both the unserved orders and remaining stock at every date.
//!
//! Price the remaining trucks backward. Each class can use any truck
//! after paying its toll. Add each remaining toll back just once, since
//! at most one class can use it. The two independent savings tables
//! therefore bound all joint continuations of a partial schedule.
//! Enumerate only those that can still improve the best joint cost.

mod rows;

use super::super::UNIT;
use super::{Class, Fleet, Layout, PERIODS, PRODUCTS, Trucks, VEHICLES, WIDTH, WORK};
use crate::pdlp::milp::backlog::plan::Axis;

#[derive(Clone, Copy, Default)]
struct Trip {
    room: u64,
    start: u16,
    end: u16,
    // First row offset in Model::index, before loading this truck.
    block: u32,
    offset: usize,
}

const _: () = assert!(WIDTH <= u16::MAX as usize);
// A dense array of packed words fits in 16 KiB at this size. Keep
// direct indexing on small cases and compact wider products by row.
const DENSE: usize = WIDTH / 4;

impl Trip {
    fn range(self) -> std::ops::Range<usize> {
        usize::from(self.start)..usize::from(self.end)
    }
}

#[derive(Clone, Copy)]
struct Offer {
    gain: i64,
    key: u16,
    block: u16,
    low: u16,
}

struct Model {
    axes: [Axis; 32],
    packed: Vec<u64>,
    // The low digit is the widest order on compact tables. Each
    // step along a row adds one tick of capacity and stock usage.
    span: usize,
    unit: u64,
    index: Vec<u16>,
    high: u64,
    trips: [Trip; VEHICLES + 1],
    offers: Vec<Offer>,
    upper: Vec<u16>,
    shift: u32,
}

struct Work<'a> {
    left: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Work<'_> {
    fn charge(&mut self, n: usize) -> Option<()> {
        let before = self.left;
        self.left = self.left.checked_sub(n)?;
        (before / 4096 == self.left / 4096 || !(self.stop)()).then_some(())
    }
}

impl Model {
    fn read<const DIRECT: usize>(
        f: &Fleet,
        g: &Class,
        layout: &Layout,
        data: &Trucks,
        work: &mut Work<'_>,
    ) -> Option<Self> {
        let n = layout.n;
        let scale = data.scale;
        let pools = f.stocks.len() / f.days;
        let mut stock = [[0; PERIODS]; PRODUCTS];

        // Earlier shipments must respect every later balance in
        // their own pool, even when both share one visit fee.
        for (j, (&weight, levels)) in g.weight.iter().zip(&mut stock).enumerate() {
            if weight == 0 {
                continue;
            }

            let mut limit = i64::MAX;

            for t in (0..f.days).rev() {
                let free = f.stocks[t * pools + j].available * weight / layout.volume;
                limit = limit.min(free);
                levels[t] = limit;
            }
        }

        let mut axes = [Axis { step: 1, size: 1 }; 32];
        let mut field = [0; 32];
        let mut units = [0; 32];
        let mut width = 1;
        let mut high = 0u64;
        let mut total = [0; PRODUCTS];

        for c in &g.customers {
            let group = &f.groups[c.group];

            for (&k, p) in group.streams.iter().zip(c.products()) {
                let b = &f.balances[(f.days - 1) * f.n + k];
                let maximum =
                    (b.amount as i64 * p.weight / layout.volume).min(stock[p.stock][f.days - 1]);

                if maximum >= (usize::from(u16::MAX) / width) as i64 {
                    return None;
                }
                let maximum = maximum as usize;
                axes[k] = Axis {
                    step: 1,
                    size: maximum + 1,
                };

                width *= maximum + 1;

                // When a single inventory price already handles all
                // the coupling, avoid a large table of unbounded loads.
                if width > WIDTH && data.independent(f) {
                    return None;
                }

                field[k] = super::layout::field(&mut high, maximum)?;
                total[p.stock] += maximum;
                units[k] = layout.volume * (scale / p.weight);
            }
        }

        // Each delivery increments its order, its stock usage,
        // and the total load. Share the latter two fields if they
        // always measure the same quantity.
        let mut pool_step = [0; PRODUCTS];
        let mut room_by_date = [0; PERIODS];
        let limit: usize = total.iter().sum();
        let mut capacity = [limit as i64; PERIODS];

        for (pool, &maximum) in total.iter().enumerate() {
            if maximum == 0 || stock[pool][0] >= maximum as i64 {
                continue;
            }
            if layout.pools.is_power_of_two() {
                capacity = stock[pool];
                continue;
            }

            let unit = super::layout::field(&mut high, maximum)?;
            pool_step[pool] = unit;

            for (row, &available) in room_by_date.iter_mut().zip(&stock[pool]) {
                *row += unit * available.min(maximum as i64) as u64;
            }
        }

        let sum = super::layout::field(&mut high, limit)?;

        for (row, available) in room_by_date.iter_mut().zip(capacity) {
            *row += high + sum * available.min(limit as i64) as u64;
        }

        // Put the widest order in the low digit to minimize the
        // number of rows, independently of the input column order.
        let fastest = if width > DIRECT {
            axes.iter()
                .enumerate()
                .max_by_key(|(_, a)| a.size)
                .map(|(k, _)| k)
        } else {
            None
        };

        let span = fastest.map_or(1, |k| axes[k].size);
        let mut stride = 1;
        let mut unit = 0;

        let mut packed = vec![0u64; width / span];

        for c in &g.customers {
            for (&k, p) in f.groups[c.group].streams.iter().zip(c.products()) {
                let axis = axes[k];

                axes[k].step = stride * span;

                if axis.size <= 1 {
                    continue;
                }

                let tick = field[k] + sum + pool_step[p.stock];

                if fastest == Some(k) {
                    axes[k].step = 1;
                    unit = tick;
                    continue;
                }

                for j in stride..stride * axis.size {
                    packed[j] = packed[j - stride] + tick;
                }
                stride *= axis.size;
            }
        }

        let mut trips = [Trip::default(); VEHICLES + 1];
        let mut cells = 0;
        let mut states = 1;
        let mut offers = Vec::new();

        for (i, s) in layout.slots[..n].iter().enumerate() {
            let t = s.day;

            // Identical vehicles can use the same list of loads.
            // Keep their positions separate in the value table.
            if i > 0 {
                let prior = &layout.slots[i - 1];

                if prior.day == t
                    && prior.capacity == s.capacity
                    && g.customers.iter().all(|c| {
                        let fee = |id: usize| f.stops[c.stops[t][id] as usize].fee;
                        fee(prior.id) == fee(s.id)
                    })
                {
                    trips[i] = Trip {
                        offset: cells,
                        ..trips[i - 1]
                    };

                    cells += states;
                    continue;
                }
            }

            let start = offers.len();

            work.charge(width * f.n)?;

            let mut end = 1;
            let mut room = room_by_date[t];

            for c in &g.customers {
                for (&k, p) in f.groups[c.group].streams.iter().zip(c.products()) {
                    let demand = f.balances[t * f.n + k].amount as i64 * p.weight / layout.volume;
                    let due = demand.min(stock[p.stock][t]).min(axes[k].size as i64 - 1) as usize;
                    room += field[k] * due as u64;
                    end += axes[k].step * due;
                }
            }
            // One truck can make several stops. Charge its fee once
            // for all products of each customer. Dropping a stop whose
            // entire saving cannot cover the fee only frees resources.
            // Positive quantities consume the same three resources at
            // every increment. Stop the row at its first invalid load.
            for (block, &base) in packed[..end.div_ceil(span)].iter().enumerate() {
                'loads: for low in usize::from(block == 0)..span {
                    let key = block * span + low;
                    let load = base + low as u64 * unit;

                    if (room - load) & high != high || load / sum > s.capacity as u64 {
                        break;
                    }

                    let mut gain = 0;

                    for c in &g.customers {
                        let mut saving = 0;
                        let mut sent = false;

                        for &k in &f.groups[c.group].streams[..c.count] {
                            let amount = axes[k].amount(key) as i64;
                            sent |= amount != 0;
                            saving += amount * units[k] * f.balances[t * f.n + k].penalty;
                        }
                        if sent {
                            saving -= f.stops[c.stops[t][s.id] as usize].fee * scale;

                            if saving <= 0 {
                                continue 'loads;
                            }
                            gain += saving;
                        }
                    }

                    if offers.len() >= WIDTH {
                        return None;
                    }
                    if span > 1 && offers.is_empty() {
                        offers.reserve(16);
                    }
                    offers.push(Offer {
                        key: key as u16,
                        block: block as u16,
                        low: low as u16,
                        gain,
                    });
                }
            }
            trips[i] = Trip {
                block: 0,
                start: start as u16,
                room,
                end: offers.len() as u16,
                offset: cells,
            };

            // Only orders already released can have been served.
            cells += states;
            states = end;
        }
        trips[n].offset = cells;
        let bits = i64::BITS - (g.base * scale).leading_zeros();

        let mut model = Self {
            axes,
            packed,
            span,
            unit,
            index: Vec::new(),
            high,
            trips,
            offers,
            upper: Vec::new(),
            shift: bits.saturating_sub(15),
        };
        let entries = if span == 1 {
            cells + states
        } else {
            model.compress(layout, sum, states, work)?
        };
        model.upper = vec![0; entries];
        Some(model)
    }

    fn load(&self, k: usize) -> u64 {
        self.packed[k / self.span] + (k % self.span) as u64 * self.unit
    }

    fn price(&mut self, i: usize, work: &mut Work<'_>) -> Option<i64> {
        if self.span > 1 {
            return self.price_rows(i, work);
        }
        let trip = self.trips[i];
        let bids = &self.offers[trip.range()];
        let prev = if i == 0 {
            self.high
        } else {
            self.trips[i - 1].room
        };

        let (before, after) = self.upper.split_at_mut(self.trips[i + 1].offset);
        let here = &mut before[trip.offset..];
        let mut sum = 0i128;
        let mut count = 0;

        work.charge(here.len())?;

        for (k, v) in here.iter_mut().enumerate() {
            let load = self.packed[k];

            if (prev - load) & self.high != self.high {
                continue;
            }
            let free = trip.room - load;
            let skip = i64::from(after[k]) << self.shift;
            let mut best = skip;

            work.charge(bids.len())?;

            for &Offer { key, gain, .. } in bids {
                let m = usize::from(key);

                if (free - self.packed[m]) & self.high == self.high {
                    best = best.max(gain + (i64::from(after[k + m]) << self.shift));
                }
            }

            // Round future savings up and tolls down. Both operations
            // can only loosen the upper bound. The actual path keeps
            // its exact integer gain throughout the joint search.
            *v = u16::try_from((best + ((1 << self.shift) - 1)) >> self.shift).ok()?;
            sum += i128::from(best - skip);
            count += 1;
        }

        Some((sum / count) as i64)
    }

    fn charge(&mut self, i: usize, toll: i64) {
        let cost = (toll >> self.shift).min(i64::from(u16::MAX)) as u16;

        if cost == 0 {
            return;
        }

        if self.span > 1 {
            self.charge_rows(i, cost);
            return;
        }
        let (before, after) = self.upper.split_at_mut(self.trips[i + 1].offset);

        for (v, &skip) in before[self.trips[i].offset..].iter_mut().zip(after.iter()) {
            *v = v.saturating_sub(cost).max(skip);
        }
    }

    fn bound(&self, i: usize, k: usize) -> i64 {
        let trip = self.trips[i];

        if trip.offset == self.upper.len() {
            return 0;
        }
        let position = if self.span == 1 {
            k
        } else {
            let row = trip.block as usize + k / self.span;
            usize::from(self.index[row]) + k % self.span
        };
        i64::from(self.upper[trip.offset + position]) << self.shift
    }
}

struct Search<'a> {
    sides: [Model; 2],
    work: Work<'a>,
    n: usize,
    prices: [i64; VEHICLES + 1],
    best: i64,
    answer: [[u16; VEHICLES]; 2],
    current: [[u16; VEHICLES]; 2],
}

// Measure each class in its own volume units. If total demand
// would fill the fleet, charge the full estimated opportunity cost.
// The toll reaches zero when spare space could fit the load again.
// Each dated bound stays valid for any nonnegative discount.
fn pressure(data: &Trucks, layouts: [&Layout; 2]) -> i64 {
    let mut load = 0;

    for (g, l) in data.classes.iter().zip(layouts) {
        let q = g.volume() / l.volume;
        let space = l.slots[..l.n]
            .iter()
            .map(|s| s.capacity as i64)
            .sum::<i64>();
        load += q.min(space) * UNIT / space.max(1);
    }

    (2 * load - UNIT).clamp(0, UNIT)
}

impl Search<'_> {
    fn price(&mut self, pressure: i64) -> Option<()> {
        for i in (0..self.n).rev() {
            let a = self.sides[0].price(i, &mut self.work)?;
            let b = self.sides[1].price(i, &mut self.work)?;
            // Each class estimates the opportunity cost of removing
            // this vehicle over all permissible incoming loads. Use
            // the lower of those averages as a shared price. Any
            // nonnegative choice is valid, including the overflow cap.
            let rate = i128::from(a.min(b)) * i128::from(pressure) / i128::from(UNIT);
            let toll = (rate as i64).min((1 << 62) - self.prices[i + 1]);
            self.prices[i] = toll + self.prices[i + 1];

            for g in &mut self.sides {
                g.charge(i, toll);
            }
        }
        Some(())
    }

    // Build a feasible schedule before branching. The two tables
    // estimate the value of keeping orders for later. Prefer a load
    // with the largest gain over skipping, breaking ties in favor
    // of earlier savings. Only the exact gains set the incumbent.
    fn seed(&mut self) -> Option<()> {
        let mut pos = [0; 2];

        for i in 0..self.n {
            let mut choice = (0, 0, 0, 0);

            for (j, m) in self.sides.iter().enumerate() {
                let k = pos[j];
                let trip = m.trips[i];
                let free = trip.room - m.load(k);
                let skip = m.bound(i + 1, k);
                let bids = &m.offers[trip.range()];
                self.work.charge(bids.len())?;

                for &Offer { key, gain: v, .. } in bids {
                    let q = usize::from(key);

                    if (free - m.load(q)) & m.high == m.high {
                        let gain = v + m.bound(i + 1, k + q) - skip;
                        choice = choice.max((gain, v, j, q));
                    }
                }
            }

            let (_, v, j, q) = choice;
            self.best += v;
            self.answer[j][i] = q as u16;
            pos[j] += q;
        }
        Some(())
    }

    fn visit(&mut self, i: usize, pos: [usize; 2], gain: i64) -> Option<()> {
        if i == self.n {
            if gain > self.best {
                self.best = gain;
                self.answer = self.current;
            }
            return Some(());
        }
        self.work.charge(1)?;
        let mut idle = gain + self.prices[i + 1];
        let mut extra = [0; 2];

        for (j, m) in self.sides.iter().enumerate() {
            let skip = m.bound(i + 1, pos[j]);
            idle += skip;
            extra[j] = m.bound(i, pos[j]) - skip + self.prices[i] - self.prices[i + 1];
        }
        // One class can improve on skipping this vehicle. Take the
        // larger opportunity and leave the other class unchanged.
        let first = usize::from(extra[0] < extra[1]);

        if idle + extra[first] <= self.best {
            return Some(());
        }
        self.current[0][i] = 0;
        self.current[1][i] = 0;

        if idle > self.best {
            self.visit(i + 1, pos, gain)?;
        }

        for j in [first, first ^ 1] {
            if idle + extra[j] <= self.best {
                break;
            }
            let m = &self.sides[j];
            let k = pos[j];
            let trip = m.trips[i];
            let free = trip.room - m.load(k);
            let rest = idle - m.bound(i + 1, k);
            let bids = trip.range();
            self.work.charge(bids.len())?;

            for bid in bids.rev() {
                let m = &self.sides[j];
                let Offer { key, gain: v, .. } = m.offers[bid];
                let q = usize::from(key);

                if (free - m.load(q)) & m.high != m.high
                    || rest + v + m.bound(i + 1, k + q) <= self.best
                {
                    continue;
                }

                let mut next = pos;
                next[j] += q;
                self.current[j][i] = q as u16;
                self.visit(i + 1, next, gain + v)?;
                self.current[j][i] = 0;

                if idle + extra[j] <= self.best {
                    break;
                }
            }
        }
        Some(())
    }
}

pub(super) fn allocate(
    f: &Fleet,
    data: &Trucks,
    layouts: [&Layout; 2],
    x: &mut [f64],
    stop: &dyn Fn() -> bool,
) -> Option<i64> {
    solve::<DENSE>(f, data, layouts, x, stop)
}

pub(super) fn solve<const DIRECT: usize>(
    f: &Fleet,
    data: &Trucks,
    layouts: [&Layout; 2],
    x: &mut [f64],
    stop: &dyn Fn() -> bool,
) -> Option<i64> {
    if stop() {
        return None;
    }
    let mut work = Work { left: WORK, stop };
    let mut read =
        |i: usize| Model::read::<DIRECT>(f, &data.classes[i], layouts[i], data, &mut work);
    let mut search = Search {
        sides: [read(0)?, read(1)?],
        work,
        n: layouts[0].n,
        prices: [0; VEHICLES + 1],
        best: 0,
        answer: [[0; VEHICLES]; 2],
        current: [[0; VEHICLES]; 2],
    };
    search.price(pressure(data, layouts))?;
    search.seed()?;
    search.visit(0, [0, 0], 0)?;

    for (i, layout) in layouts.iter().enumerate() {
        layout.lift(&data.classes[i], f, x, data.scale, |v, k| {
            Some(search.sides[i].axes[k].amount(search.answer[i][v] as usize))
        });
    }

    Some((data.classes[0].base + data.classes[1].base) * data.scale - search.best)
}

#[cfg(test)]
mod tests {
    use super::super::tests::input;
    use super::*;

    #[test]
    fn large_orders_need_only_the_space_of_trucks_already_available() {
        let (mut f, n) = input(37);
        let stream = f.groups[0].streams[0];
        let count = usize::from(u16::MAX) - 1;

        for (i, b) in f.balances.iter_mut().enumerate() {
            b.amount = if i % f.n == stream { count } else { 0 };
            b.penalty = if i < f.n { 40 } else { 30 };
        }

        for vehicle in &mut f.vehicles {
            vehicle.free = 37;
        }

        for s in &mut f.stops {
            s.fee = 1;
        }

        for s in &mut f.stocks {
            s.available = count as i64 + 1;
        }

        let solve = |f: &Fleet| {
            let data = Trucks::read(f).unwrap();
            let layouts = data
                .classes
                .each_ref()
                .map(|g| Layout::read(f, &data, g).unwrap());

            let mut x = vec![0.; n];
            let read = |stop: &dyn Fn() -> bool| {
                Model::read::<DENSE>(
                    f,
                    &data.classes[0],
                    &layouts[0],
                    &data,
                    &mut Work { left: WORK, stop },
                )
            };
            assert!(read(&|| true).is_none());
            let model = read(&|| false)?;
            assert_eq!(model.packed.len(), 1);
            // Before the four trips, one order has 1, 38, 75 and
            // 112 possible amounts. Several rows span multiple batches.
            assert_eq!(model.upper.len(), 1 + 38 + 75 + 112);
            assert_eq!(model.span, count + 1);
            let fee = allocate(f, &data, layouts.each_ref(), &mut x, &|| false)?;
            assert_eq!(x[f.balances[f.n + stream].column], (count - 4 * 37) as f64);

            Some(fee)
        };
        assert_eq!(solve(&f), Some(count as i64 * 40 - 2 * 37 * (40 + 30) + 4));

        for b in &mut f.balances {
            if b.amount > 0 {
                b.amount += 1;
            }
        }
        // Neither the key nor the final prefix count may wrap.
        assert_eq!(solve(&f), None);
    }

    #[test]
    fn only_equal_fees_and_effective_capacities_can_share_offers() {
        let (mut f, _) = input(7);

        for vehicle in &mut f.vehicles {
            vehicle.free = 2;
        }

        for stop in &mut f.stops {
            stop.fee = 1;
        }

        for stock in &mut f.stocks {
            stock.available = 10;
        }

        let build = |f: &Fleet| {
            let data = Trucks::read(f).unwrap();
            let class = &data.classes[0];
            let layout = Layout::read(f, &data, class).unwrap();
            let mut work = Work {
                left: WORK,
                stop: &|| false,
            };

            Model::read::<DENSE>(f, class, &layout, &data, &mut work).unwrap()
        };
        let m = build(&f);
        assert!(!m.trips[0].range().is_empty());
        assert_eq!(m.trips[0].range(), m.trips[1].range());
        assert_ne!(m.trips[0].offset, m.trips[1].offset);
        assert_eq!(m.trips[2].range(), m.trips[3].range());
        assert_ne!(m.trips[1].range(), m.trips[2].range());

        let data = Trucks::read(&f).unwrap();
        let other = data.classes[0].customers[0].stops[0][1] as usize;
        let truck = f.stops[other].vehicle;
        f.stops[other].fee += 1;
        let m = build(&f);
        assert_ne!(m.trips[0].range(), m.trips[1].range());
        f.stops[other].fee -= 1;
        f.vehicles[truck].free = 0;
        let m = build(&f);
        assert_ne!(m.trips[0].range(), m.trips[1].range());
    }
}
