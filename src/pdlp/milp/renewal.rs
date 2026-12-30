//! Replace ageing stock to meet two coupled demands under a spending
//! limit each period. A younger unit costs no more to keep and
//! fetches at least as much on resale. Compare only equal ages if
//! replacing an older unit could violate a future output constraint.
//! Compare the counts up to each age. When all are at least
//! as large, match the other inventory from youngest to oldest
//! and sell any unmatched units at the next opportunity.

use super::{
    Incumbent, Problem, candidate,
    rounding::{product, sum},
};
use std::collections::HashMap;

mod model;
mod orientation;

pub(super) use orientation::orientations;

const LIFE: usize = 8;

type Stock = [[u8; LIFE]; 2];

// Both the service life and the column count are checked by the
// reader. Keep the two age-ordered maps inline with the period.
struct Class {
    life: usize,
    active: [u16; LIFE],
    sale: [u16; LIFE],
    buy: usize,
    setup: Option<usize>,
    shortage: usize,
    allowance: u32,
    rate: f64,
    capacity: [u32; LIFE],
    credit: [i64; LIFE],
    keep: [i64; LIFE],
    purchase: i64,
    fixed: i64,
    limit: u8,
    initial_cap: [u8; LIFE],
}

impl Class {
    fn output(&self, stock: &[u8; LIFE]) -> u32 {
        self.capacity
            .iter()
            .zip(stock)
            .map(|(&c, &n)| c * u32::from(n))
            .sum()
    }
}

struct Period {
    prefix: [bool; 2],
    classes: [Class; 2],
    demand: u32,
    minimum: u32,
    maximum: u32,
    budget: i64,
}

struct Model {
    start: Stock,
    periods: Vec<Period>,
    final_sales: [[u16; LIFE]; 2],
}

impl Period {
    // The second class is cheaper. Fill its remaining allowance
    // first, leaving the required minimum to the first class.
    fn shortage(&self, a: u32, b: u32) -> [u32; 2] {
        let missing = self.demand.saturating_sub(a + b);
        let space = (self.maximum - b).min(self.classes[1].allowance);
        let x = self
            .minimum
            .saturating_sub(a)
            .max(missing.saturating_sub(space));
        [x, missing.saturating_sub(x)]
    }

    fn charge(&self, a: u32, b: u32, prior: f64) -> Option<f64> {
        let mut cost = prior;

        for (c, units) in self.classes.iter().zip(self.shortage(a, b)) {
            if units > c.allowance {
                return None;
            }
            if units > 0 {
                // Directed operations preserve exact charges, including
                // integral and binary fractions. A fused lower bound can
                // be tighter if both individual operations would round.
                let q = f64::from(units);
                let floor = sum(cost, product(c.rate, q).0).0;
                cost = c.rate.mul_add(q, cost).next_down().max(floor).max(cost);
            }
        }
        Some(cost)
    }
}

impl Model {
    fn point(&self, p: &Problem, ids: &[usize], tol: f64, path: &[Stock]) -> Option<Incumbent> {
        let mut x = vec![0.; p.num_vars()];
        let mut old = &self.start;

        for (t, (period, stock)) in self.periods.iter().zip(path).enumerate() {
            let mut output = [0; 2];

            for (i, c) in period.classes.iter().enumerate() {
                let quantity = &stock[i];
                let age = c.life;
                output[i] = c.output(quantity);
                x[c.buy] = f64::from(quantity[0]);

                if let Some(j) = c.setup {
                    x[j] = f64::from(quantity[0] > 0);
                }

                for (j, &col) in c.active[..age].iter().enumerate() {
                    x[usize::from(col)] = f64::from(quantity[j]);
                }
                // There is no retiring cohort at entry.
                let sales = age - usize::from(t == 0);

                for (j, &col) in c.sale[..sales].iter().enumerate() {
                    let held = if j + 1 == age { 0 } else { quantity[j + 1] };
                    x[usize::from(col)] = f64::from(old[i][j] - held);
                }
                if t + 1 == self.periods.len() {
                    for (j, &col) in self.final_sales[i][..age].iter().enumerate() {
                        x[usize::from(col)] = f64::from(quantity[j]);
                    }
                }
            }

            let shortage = period.shortage(output[0], output[1]);

            for (c, q) in period.classes.iter().zip(shortage) {
                x[c.shortage] = f64::from(q);
            }

            old = stock;
        }

        candidate(p, x, ids, tol)
    }
}

// One byte per cumulative count, with the top bit available to
// compare all ages in both classes without borrowing across bytes.
fn counts(stock: Stock, prefix: [bool; 2]) -> u128 {
    let mut counts = [0; 2 * LIFE];

    for ((group, slots), cumulative) in stock
        .iter()
        .zip(counts.as_chunks_mut::<LIFE>().0)
        .zip(prefix)
    {
        if !cumulative {
            *slots = *group;
            continue;
        }

        let mut n = 0;

        for (slot, &q) in slots.iter_mut().zip(group) {
            n += q;
            *slot = n;
        }
    }

    u128::from_le_bytes(counts)
}

fn dominates(x: u128, y: u128) -> bool {
    const TOP: u128 = u128::from_le_bytes([128; 2 * LIFE]);
    ((x | TOP) - y) & TOP == TOP
}

struct Label {
    stock: Stock,
    parent: usize,
    cost: f64,
    counts: u128,
}

const PAGE: usize = 32;
const INLINE: usize = 4;
const CHUNK: usize = 16;

// Store only the page number for each block of potential keys.
// The first four pages are inline. Further visits share a 4 KiB
// allocation across sixteen pages, in order of first use.
#[derive(Default)]
struct Prices {
    first: [Option<[i64; PAGE]>; INLINE],
    pages: Vec<u16>,
    assigned: usize,
    chunks: Vec<Box<[[i64; PAGE]; CHUNK]>>,
}

impl Prices {
    fn extend(&mut self, end: usize) {
        self.pages
            .resize(end.div_ceil(PAGE).saturating_sub(INLINE), 0);
    }

    fn entry(&mut self, index: usize) -> &mut i64 {
        let page = index / PAGE;

        if page < INLINE {
            return &mut self.first[page].get_or_insert([i64::MIN; PAGE])[index % PAGE];
        }
        let number = &mut self.pages[page - INLINE];

        if *number == 0 {
            if self.assigned.is_multiple_of(CHUNK) {
                self.chunks.push(Box::new([[i64::MIN; PAGE]; CHUNK]));
            }
            // Cash limits the mixed-radix directory to 2^20
            // entries, so even a full directory uses at most
            // 2^15 pages, including the inline pages.
            self.assigned += 1;
            *number = self.assigned as u16;
        }
        let k = usize::from(*number) - 1;
        &mut self.chunks[k / CHUNK][k % CHUNK][index % PAGE]
    }
}

// One row per retained inventory of the capped class. Within a row
// the independent counts of the other class form a mixed-radix
// index. Selling one unit subtracts the stride for its age.
#[derive(Default)]
struct Cash {
    prices: Prices,
    stride: [usize; LIFE],
    width: usize,
    rows: HashMap<[u8; LIFE], usize>,
    sparse: HashMap<Stock, i64>,
}

impl Cash {
    fn new(period: &Period, previous: &[Label]) -> Self {
        let c = &period.classes[0];
        let mut stride = [0; LIFE];
        let mut width = 1;

        for (j, step) in stride.iter_mut().enumerate().take(c.life).skip(1) {
            let maximum = previous
                .iter()
                .map(|l| l.stock[0][j - 1])
                .max()
                .unwrap_or(0);

            *step = width;
            width *= 1 + usize::from(maximum.min(c.initial_cap[j]));

            if width > 65_536 {
                return Self::default();
            }
        }

        Self {
            stride,
            width,
            ..Self::default()
        }
    }

    fn key(&mut self, stock: &Stock) -> Option<usize> {
        if self.width == 0 {
            return None;
        }

        let offset = if let Some(&offset) = self.rows.get(&stock[1]) {
            offset
        } else {
            // Reserve indices only for inventories we see. Very
            // wide or numerous rows still use the full stock key.
            let offset = self.rows.len() * self.width;
            let end = offset + self.width;

            if end > 1_048_576 || self.rows.len() >= 131_072 {
                return None;
            }

            self.prices.extend(end);
            self.rows.insert(stock[1], offset);

            offset
        };
        let column = self
            .stride
            .iter()
            .zip(&stock[0])
            .map(|(&s, &n)| s * usize::from(n))
            .sum::<usize>();

        debug_assert!(column < self.width);

        Some(offset + column)
    }

    fn entry(&mut self, stock: &Stock, key: Option<usize>) -> Option<&mut i64> {
        if let Some(index) = key {
            Some(self.prices.entry(index))
        } else {
            if self.sparse.len() >= 131_072 {
                return None;
            }
            Some(self.sparse.entry(*stock).or_insert(i64::MIN))
        }
    }
}

struct Frontier<'a, F> {
    period: &'a Period,
    labels: Vec<Label>,
    best: Cash,
    work: usize,
    stop: F,
}

impl<F: Fn() -> bool> Frontier<'_, F> {
    fn spend(&mut self, n: usize) -> Option<()> {
        self.work += n;

        if self.work % 16384 < n && (self.work > 128_000_000 || (self.stop)()) {
            return None;
        }
        Some(())
    }

    fn advance(&mut self, parent: usize, old: &Label) -> Option<()> {
        // Start by selling every old unit. Retaining one forgoes
        // its resale value and charges its maintenance.
        let mut cash = self.period.budget;
        let mut kept = Stock::default();

        for (g, c) in self.period.classes.iter().enumerate() {
            for (j, &q) in old.stock[g].iter().enumerate() {
                cash += c.credit[j] * i64::from(q);

                if g == 0 && j + 1 < c.life {
                    let k = q.min(c.initial_cap[j + 1]);
                    kept[g][j + 1] = k;
                    cash -= c.keep[j + 1] * i64::from(k);
                }
            }
        }
        let room = self.period.maximum;
        self.keep_capped(parent, old, cash, &mut kept, 1, room)
    }

    fn keep_capped(
        &mut self,
        parent: usize,
        old: &Label,
        cash: i64,
        stock: &mut Stock,
        j: usize,
        room: u32,
    ) -> Option<()> {
        let c = &self.period.classes[1];

        if j == c.life || room == 0 {
            let key = self.best.key(stock);
            return self.retain(parent, old.cost, cash, stock, key, 1);
        }
        let limit = old.stock[1][j - 1].min(c.initial_cap[j]);
        let price = c.keep[j];

        for q in 0..=u32::from(limit).min(room / c.capacity[j]) {
            stock[1][j] = q as u8;
            self.keep_capped(
                parent,
                old,
                cash - i64::from(q) * price,
                stock,
                j + 1,
                room - q * c.capacity[j],
            )?;
        }
        stock[1][j] = 0;
        Some(())
    }

    fn retain(
        &mut self,
        parent: usize,
        cost: f64,
        cash: i64,
        stock: &mut Stock,
        key: Option<usize>,
        age: usize,
    ) -> Option<()> {
        self.spend(1)?;
        // Parent schedules arrive in increasing cost order. At
        // identical holdings an earlier visit with at least this
        // much cash covers every way to sell further units too.
        let best = self.best.entry(stock, key)?;

        if cash <= *best {
            return Some(());
        }

        *best = cash;

        if cash >= 0 {
            self.buy(parent, cost, cash, *stock)?;
        }

        // Sales of different ages commute. Every subset of this
        // parent's stock has a unique nondecreasing sale order.
        // If a previous parent covered this state, it also covered
        // every subset in its own order, with at least as much cash.
        for j in age..self.period.classes[0].life {
            if stock[0][j] != 0 {
                stock[0][j] -= 1;
                self.retain(
                    parent,
                    cost,
                    cash + self.period.classes[0].keep[j],
                    stock,
                    key.map(|i| i - self.best.stride[j]),
                    j,
                )?;
                stock[0][j] += 1;
            }
        }
        Some(())
    }

    fn buy(&mut self, parent: usize, cost: f64, cash: i64, mut stock: Stock) -> Option<()> {
        let [a, b] = &self.period.classes;
        let one = a.output(&stock[0]);
        let two = b.output(&stock[1]);
        let room = self.period.maximum.checked_sub(two);
        let Some(room) = room else {
            return Some(());
        };

        // At fixed holdings and a fixed second purchase, buying
        // the most first-class units is dominant. Surplus can
        // always be sold again in the following period.
        for second in 0..=u32::from(b.limit).min(room / b.capacity[0]) {
            let left = cash - i64::from(second) * b.purchase - if second > 0 { b.fixed } else { 0 };

            if left < 0 {
                break;
            }
            let first = ((left - a.fixed).max(0) / a.purchase).min(i64::from(a.limit));
            stock[0][0] = first as u8;
            stock[1][0] = second as u8;
            let Some(cost) = self.period.charge(
                one + a.capacity[0] * first as u32,
                two + b.capacity[0] * second,
                cost,
            ) else {
                self.spend(1)?;
                continue;
            };
            self.spend(1 + 2 * self.labels.len())?;

            let counts = counts(stock, self.period.prefix);

            if self
                .labels
                .iter()
                .any(|e| e.cost <= cost && dominates(e.counts, counts))
            {
                continue;
            }

            self.labels
                .retain(|e| e.cost < cost || !dominates(counts, e.counts));
            self.labels.push(Label {
                stock,
                parent,
                cost,
                counts,
            });

            if self.labels.len() == 4096 {
                return None;
            }
        }
        Some(())
    }

    fn finish(mut self) -> Vec<Label> {
        self.labels.sort_unstable_by(|a, b| {
            a.cost
                .total_cmp(&b.cost)
                .then_with(|| b.counts.cmp(&a.counts))
        });
        self.labels
    }
}

impl Period {
    fn next(&self, prev: &[Label], width: usize, stop: impl Fn() -> bool) -> Option<Vec<Label>> {
        if stop() {
            return None;
        }
        let mut search = Frontier {
            period: self,
            labels: Vec::new(),
            best: Cash::new(self, prev),
            work: 0,
            stop: &stop,
        };

        // Ties with greater liquidation value first make
        // more later visits redundant.
        let mut prices = Vec::with_capacity(prev.len());

        for (i, label) in prev.iter().enumerate() {
            let value = self
                .classes
                .iter()
                .zip(&label.stock)
                .flat_map(|(c, stock)| c.credit.iter().zip(stock))
                .map(|(&price, &units)| price * i64::from(units))
                .sum::<i64>();
            prices.push((label.cost, -value, i));
        }

        prices.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));

        for (_, _, i) in prices.into_iter().take(width) {
            search.advance(i, &prev[i])?;
        }

        Some(search.finish())
    }
}

fn sequence(levels: &[Vec<Label>]) -> Vec<Stock> {
    let mut parent = 0;
    let mut path = Vec::new();

    for level in levels[1..].iter().rev() {
        let label = &level[parent];
        path.push(label.stock);
        parent = label.parent;
    }
    path.reverse();

    path
}

pub(super) enum Outcome {
    Infeasible,
    Schedule(Incumbent, f64),
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    tol: f64,
    stop: impl Fn(bool) -> bool,
    first: impl FnMut(),
) -> Option<Outcome> {
    if stop(false) {
        return None;
    }

    let model = Model::read(p, ids)?;
    search(p, ids, tol, &model, stop, first, 16)
}

fn search(
    p: &Problem,
    ids: &[usize],
    tol: f64,
    model: &Model,
    stop: impl Fn(bool) -> bool,
    mut first: impl FnMut(),
    width: usize,
) -> Option<Outcome> {
    let mut levels = vec![vec![Label {
        stock: model.start,
        parent: 0,
        cost: 0.,
        counts: 0,
    }]];

    let mut best: Option<Incumbent> = None;
    let mut checked = |path: &[Vec<Label>]| {
        if let Some(point) = model.point(p, ids, tol, &sequence(path))
            && best.as_ref().is_none_or(|b| point.objective < b.objective)
        {
            if best.is_none() {
                first();
            }
            best = Some(point);
        }
        best.is_some()
    };

    let mut incumbent = false;
    let mut tried = false;
    let mut bound = 0.;

    for (t, period) in model.periods.iter().enumerate() {
        // If the frontier grows, try completing the schedule once with a
        // small set of parents. Resume the full search from the same
        // inventory choices whether or not this succeeds.
        if !tried && levels[t].len() >= 2 * width && t + 1 < model.periods.len() {
            let count = levels.len();

            for step in &model.periods[t..] {
                let Some(next) = step.next(levels.last()?, width, || stop(false)) else {
                    break;
                };

                if next.is_empty() {
                    break;
                }
                levels.push(next);
            }
            if levels.len() == model.periods.len() + 1 {
                incumbent = checked(&levels);
            }
            levels.truncate(count);
            tried = true;
        }

        let Some(next) = period.next(&levels[t], usize::MAX, || stop(incumbent)) else {
            break;
        };
        // Shortages have nonnegative prices. Only complete levels
        // can raise the lower bound, including on interruption.
        let Some(cheapest) = next.first() else {
            // Every parent was explored and even the relaxed stock
            // model ran out of schedules. A truncated pass or a work
            // limit above must never yield this conclusion.
            return (!incumbent).then_some(Outcome::Infeasible);
        };
        bound = cheapest.cost;
        levels.push(next);
    }
    if levels.len() == model.periods.len() + 1 {
        checked(&levels);
    }

    best.map(|p| {
        let lower = bound.min(p.objective);
        Outcome::Schedule(p, lower)
    })
}

#[cfg(test)]
mod tests;
