//! When capacities over the entire horizon are expensive to tabulate,
//! use a coordinate per product instead. At a fixed set of available
//! vehicles a class needs only cumulative deliveries. They determine
//! both the unserved orders and remaining stock at every date.
//!
//! The sum of the two independent optima bounds the joint savings.
//! If both use a vehicle, at least one must give it up. Split on that
//! conflict and solve only the side losing the vehicle. Disjoint paths
//! attain their bound. Exhaustion of the work budget abandons the proof.

use super::{Class, Fleet, Layout, Trucks, VEHICLES, WIDTH, WORK};
use crate::pdlp::milp::backlog::plan::Axis;

#[derive(Clone, Copy, Default)]
struct Plan {
    used: u16,
    gain: i64,
    keys: [u16; VEHICLES],
}

#[derive(Clone, Copy, Default)]
struct Trip {
    room: u64,
    end: usize,
}

struct Model {
    axes: [Axis; 32],
    packed: Vec<u64>,
    high: u64,
    trips: [Trip; VEHICLES],
    offers: Vec<(usize, i64)>,
    cache: Vec<(u16, Plan)>,
}

struct Work<'a> {
    score: Vec<i64>,
    steps: Vec<u16>,
    left: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Work<'_> {
    fn charge(&mut self, n: usize) -> Option<()> {
        self.left = self.left.checked_sub(n)?;
        (!(self.stop)()).then_some(())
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
        let mut stock = layout.stock;
        for t in (1..f.days).rev() {
            stock[t - 1] = stock[t - 1].min(stock[t]);
        }
        let mut axes = [Axis { step: 1, size: 1 }; 32];
        let mut field = [0; 32];
        let mut width = 1;
        let mut high = 0u64;
        let mut total = 0;
        for c in &g.customers {
            let group = &f.groups[c.group];
            for &k in &group.streams[..c.count] {
                let b = &f.balances[(f.days - 1) * f.n + k];
                let maximum = (b.amount as i64 * layout.units).min(stock[f.days - 1]);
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
                total += maximum;
            }
        }
        let sum = super::layout::field(&mut high, total)?;
        let mut packed = vec![0u64; width];
        for c in &g.customers {
            for &k in &f.groups[c.group].streams[..c.count] {
                let axis = axes[k];
                for j in axis.step..axis.step * axis.size {
                    packed[j] = packed[j - axis.step] + field[k] + sum;
                }
            }
        }
        let mut trips = [Trip::default(); VEHICLES];
        let mut offers = Vec::new();
        for (i, s) in layout.slots[..n].iter().enumerate() {
            let t = s.day;
            work.charge(width * f.n)?;
            let mut room = high + sum * stock[t].min(total as i64) as u64;
            for c in &g.customers {
                for &k in &f.groups[c.group].streams[..c.count] {
                    let demand = f.balances[t * f.n + k].amount as i64 * layout.units;
                    room += field[k] * demand.min(axes[k].size as i64 - 1) as u64;
                }
            }
            // One truck can make several stops. Charge its fee once
            // for all products of each customer. Dropping a stop whose
            // entire saving cannot cover the fee only frees resources.
            'loads: for (key, &load) in packed.iter().enumerate().skip(1) {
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
                        saving += amount * f.balances[t * f.n + k].penalty;
                    }
                    if sent {
                        saving -= f.stops[c.stops[t][s.id] as usize].fee * layout.units;
                        if saving <= 0 {
                            continue 'loads;
                        }
                        gain += saving;
                    }
                }
                if offers.len() >= WIDTH {
                    return None;
                }
                offers.push((key, gain * (scale / layout.units)));
            }
            trips[i] = Trip {
                room,
                end: offers.len(),
            };
        }
        Some(Self {
            axes,
            packed,
            high,
            trips,
            offers,
            cache: Vec::new(),
        })
    }

    fn best(&mut self, n: usize, banned: u16, work: &mut Work<'_>) -> Option<Plan> {
        // A plan optimal on a superset remains optimal as long as
        // all vehicles it actually used are still permitted.
        if let Some((_, plan)) = self
            .cache
            .iter()
            .rev()
            .find(|(old, p)| old & !banned == 0 && p.used & banned == 0)
        {
            return Some(*plan);
        }
        let width = self.packed.len();
        let score = &mut work.score[..width];
        score.fill(-1);
        score[0] = 0;
        let mut end = 1;
        let mut best = (0, 0);
        let mut begin = 0;
        let mut active = 0u16;
        for (i, trip) in self.trips[..n].iter().enumerate() {
            let offers = &self.offers[begin..trip.end];
            begin = trip.end;
            if banned & (1 << i) != 0 || offers.is_empty() {
                continue;
            }
            if (work.stop)() {
                return None;
            }
            active |= 1 << i;
            let step = &mut work.steps[i * width..(i + 1) * width];
            step.fill(0);
            work.left = work.left.checked_sub(width)?;
            for k in (0..end).rev() {
                let old = score[k];
                if old < 0 {
                    continue;
                }
                work.left = work.left.checked_sub(offers.len())?;
                if k.is_multiple_of(256) && (work.stop)() {
                    return None;
                }
                let free = trip.room - self.packed[k];
                for &(key, gain) in offers {
                    if (free - self.packed[key]) & self.high != self.high {
                        continue;
                    }
                    let next = k + key;
                    let value = old + gain;
                    if value > score[next] {
                        score[next] = value;
                        step[next] = key as u16;
                        end = end.max(next + 1);
                        if value > best.0 {
                            best = (value, next);
                        }
                    }
                }
            }
        }
        let mut plan = Plan {
            gain: best.0,
            ..Plan::default()
        };
        let mut state = best.1;
        for i in (0..n).rev() {
            if active & (1 << i) == 0 {
                continue;
            }
            let key = work.steps[i * width + state];
            if key != 0 {
                state -= key as usize;
                plan.keys[i] = key;
                plan.used |= 1 << i;
            }
        }
        debug_assert_eq!(state, 0);
        if self.cache.len() < 128 {
            self.cache.push((banned, plan));
        }
        Some(plan)
    }
}

struct Search<'a> {
    sides: [Model; 2],
    work: Work<'a>,
    n: usize,
    best: i64,
    answer: [Plan; 2],
}

impl Search<'_> {
    fn visit(&mut self, banned: [u16; 2], pair: [Plan; 2]) -> Option<()> {
        let gain = pair[0].gain + pair[1].gain;
        if gain <= self.best {
            return Some(());
        }
        let both = pair[0].used & pair[1].used;
        if both == 0 {
            self.best = gain;
            self.answer = pair;
            return Some(());
        }
        let bit = both.isolate_lowest_one();
        let mut alt = [Plan::default(); 2];
        for i in 0..2 {
            alt[i] = self.sides[i].best(self.n, banned[i] | bit, &mut self.work)?;
        }
        let first = usize::from(pair[0].gain - alt[0].gain > pair[1].gain - alt[1].gain);
        for i in [first, first ^ 1] {
            let mut next = pair;
            next[i] = alt[i];
            let mut ban = banned;
            ban[i] |= bit;
            self.visit(ban, next)?;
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
    let n = layouts[0].n;
    let mut work = Work {
        score: Vec::new(),
        steps: Vec::new(),
        left: WORK,
        stop,
    };
    let mut read = |i: usize| Model::read(f, &data.classes[i], layouts[i], data.scale, &mut work);
    let mut sides = [read(0)?, read(1)?];
    let width = sides[0].packed.len().max(sides[1].packed.len());
    work.score.resize(width, 0);
    work.steps.resize(width * n, 0);
    let pair = [
        sides[0].best(n, 0, &mut work)?,
        sides[1].best(n, 0, &mut work)?,
    ];
    let mut search = Search {
        sides,
        work,
        n,
        best: 0,
        answer: [Plan::default(); 2],
    };
    search.visit([0; 2], pair)?;
    for (i, layout) in layouts.iter().enumerate() {
        let plan = search.answer[i];
        layout.lift(&data.classes[i], f, x, data.scale, |v, k| {
            search.sides[i].axes[k].amount(plan.keys[v] as usize)
        });
    }
    Some((data.classes[0].base + data.classes[1].base) * data.scale - search.best)
}
