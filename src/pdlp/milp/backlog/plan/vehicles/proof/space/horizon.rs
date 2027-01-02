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

use super::super::UNIT;
use super::{Class, Fleet, Layout, PERIODS, PRODUCTS, Trucks, VEHICLES, WIDTH, WORK};
use crate::pdlp::milp::backlog::plan::Axis;

#[derive(Clone, Copy, Default)]
struct Trip {
    room: u64,
    start: u16,
    end: u16,
    offset: usize,
}

const _: () = assert!(WIDTH <= u16::MAX as usize);

impl Trip {
    fn range(self) -> std::ops::Range<usize> {
        usize::from(self.start)..usize::from(self.end)
    }
}

struct Model {
    axes: [Axis; 32],
    packed: Vec<u64>,
    high: u64,
    trips: [Trip; VEHICLES + 1],
    offers: Vec<(usize, i64)>,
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
    fn read(
        f: &Fleet,
        g: &Class,
        layout: &Layout,
        scale: i64,
        work: &mut Work<'_>,
    ) -> Option<Self> {
        let n = layout.n;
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

                if maximum >= (WIDTH / width) as i64 {
                    return None;
                }
                let maximum = maximum as usize;
                axes[k] = Axis {
                    step: width,
                    size: maximum + 1,
                };

                width *= maximum + 1;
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

        let mut packed = vec![0u64; width];

        for c in &g.customers {
            for (&k, p) in f.groups[c.group].streams.iter().zip(c.products()) {
                let axis = axes[k];

                for j in axis.step..axis.step * axis.size {
                    packed[j] = packed[j - axis.step] + field[k] + sum + pool_step[p.stock];
                }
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
            'loads: for (key, &load) in packed[..end].iter().enumerate().skip(1) {
                if (room - load) & high != high || load / sum > s.capacity as u64 {
                    continue;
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
                offers.push((key, gain));
            }
            trips[i] = Trip {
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

        Some(Self {
            axes,
            packed,
            high,
            trips,
            offers,
            upper: vec![0; cells + states],
            shift: bits.saturating_sub(15),
        })
    }

    fn price(&mut self, i: usize, work: &mut Work<'_>) -> Option<i64> {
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

            for &(m, gain) in bids {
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

        let (before, after) = self.upper.split_at_mut(self.trips[i + 1].offset);

        for (v, &skip) in before[self.trips[i].offset..].iter_mut().zip(after.iter()) {
            *v = v.saturating_sub(cost).max(skip);
        }
    }

    fn bound(&self, i: usize, k: usize) -> i64 {
        i64::from(self.upper[self.trips[i].offset + k]) << self.shift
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
                let free = trip.room - m.packed[k];
                let skip = m.bound(i + 1, k);
                let bids = &m.offers[trip.range()];
                self.work.charge(bids.len())?;

                for &(q, v) in bids {
                    if (free - m.packed[q]) & m.high == m.high {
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
            let free = trip.room - m.packed[k];
            let rest = idle - m.bound(i + 1, k);
            let bids = trip.range();
            self.work.charge(bids.len())?;

            for bid in bids.rev() {
                let m = &self.sides[j];
                let (q, v) = m.offers[bid];

                if (free - m.packed[q]) & m.high != m.high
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
    if stop() {
        return None;
    }
    let mut work = Work { left: WORK, stop };
    let mut read = |i: usize| Model::read(f, &data.classes[i], layouts[i], data.scale, &mut work);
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
            search.sides[i].axes[k].amount(search.answer[i][v] as usize)
        });
    }

    Some((data.classes[0].base + data.classes[1].base) * data.scale - search.best)
}

#[cfg(test)]
mod tests {
    use super::super::tests::input;
    use super::*;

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

            Model::read(f, class, &layout, data.scale, &mut work).unwrap()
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
