//! Replace ageing stock to meet two coupled demands under a spending
//! limit each period. A younger unit can cover the same demand, costs
//! no more to keep and fetches at least as much on resale.
//! Compare the counts up to each age. When all are at least
//! as large, match the other inventory from youngest to oldest
//! and sell any unmatched units at the next opportunity.

use super::{Incumbent, Problem, candidate};

mod model;

const LIFE: usize = 8;

type Stock = [[u8; LIFE]; 2];

struct Class {
    active: Vec<usize>,
    sale: Vec<usize>,
    buy: usize,
    setup: Option<usize>,
    shortage: usize,
    allowance: u32,
    rate: f64,
    capacity: u32,
    credit: [i64; LIFE],
    keep: [i64; LIFE],
    purchase: i64,
    fixed: i64,
    limit: u8,
    initial_cap: [u8; LIFE],
}

struct Period {
    classes: [Class; 2],
    demand: u32,
    minimum: u32,
    maximum: u32,
    budget: i64,
}

struct Model {
    start: Stock,
    periods: Vec<Period>,
    final_sales: [Vec<usize>; 2],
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

    fn charge(&self, stock: &Stock, prior: f64) -> Option<f64> {
        let [a, b] = std::array::from_fn(|i| {
            self.classes[i].capacity * u32::from(stock[i].iter().sum::<u8>())
        });

        let mut cost = prior;

        for (c, units) in self.classes.iter().zip(self.shortage(a, b)) {
            if units > c.allowance {
                return None;
            }
            if units > 0 {
                cost = c.rate.mul_add(f64::from(units), cost).next_down().max(cost);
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
                let age = c.active.len();
                output[i] = u32::from(quantity.iter().sum::<u8>()) * c.capacity;
                x[c.buy] = f64::from(quantity[0]);

                if let Some(j) = c.setup {
                    x[j] = f64::from(quantity[0] > 0);
                }

                for (j, &col) in c.active.iter().enumerate() {
                    x[col] = f64::from(quantity[j]);
                }
                for (j, &col) in c.sale.iter().enumerate() {
                    let held = if j + 1 == age { 0 } else { quantity[j + 1] };
                    x[col] = f64::from(old[i][j] - held);
                }
                if t + 1 == self.periods.len() {
                    for (j, &col) in self.final_sales[i].iter().enumerate() {
                        x[col] = f64::from(quantity[j]);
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
fn cumulative(stock: Stock) -> u128 {
    let mut counts = [0; 2 * LIFE];

    for (group, slots) in stock.iter().zip(counts.as_chunks_mut::<LIFE>().0) {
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

struct Frontier<'a, F> {
    period: &'a Period,
    labels: Vec<Label>,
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
        let mut choices = Vec::new();

        for (g, class) in self.period.classes.iter().enumerate().rev() {
            for (j, &q) in old.stock[g].iter().enumerate() {
                if q == 0 {
                    continue;
                }
                cash += class.credit[j] * i64::from(q);

                if j + 1 < class.active.len() {
                    choices.push((g, j + 1, q.min(class.initial_cap[j + 1])));
                }
            }
        }
        self.retain(parent, old.cost, &choices, cash, &mut Stock::default())
    }

    fn retain(
        &mut self,
        parent: usize,
        cost: f64,
        choices: &[(usize, usize, u8)],
        cash: i64,
        stock: &mut Stock,
    ) -> Option<()> {
        self.spend(1)?;

        if let Some((&(g, j, count), rest)) = choices.split_first() {
            let price = self.period.classes[g].keep[j];
            let top = if g == 1 {
                let b = &self.period.classes[1];
                let used = u32::from(stock[1][1..].iter().sum::<u8>());
                u32::from(count).min(self.period.maximum / b.capacity - used) as u8
            } else {
                count
            };

            for q in 0..=top {
                let left = cash - price * i64::from(q);

                if left < 0 {
                    break;
                }

                stock[g][j] = q;
                self.retain(parent, cost, rest, left, stock)?;
            }
            stock[g][j] = 0;
            return Some(());
        }

        let [a, b] = &self.period.classes;
        let held = u32::from(stock[1][1..].iter().sum::<u8>());
        let room = (self.period.maximum / b.capacity).checked_sub(held);
        let Some(room) = room else {
            return Some(());
        };

        // At fixed holdings and a fixed second purchase, buying
        // the most first-class units is dominant. Surplus can
        // always be sold again in the following period.
        for second in 0..=u32::from(b.limit).min(room) {
            let left = cash - i64::from(second) * b.purchase - if second > 0 { b.fixed } else { 0 };

            if left < 0 {
                break;
            }
            let first = ((left - a.fixed).max(0) / a.purchase).min(i64::from(a.limit));
            stock[0][0] = first as u8;
            stock[1][0] = second as u8;
            let Some(cost) = self.period.charge(stock, cost) else {
                continue;
            };
            self.spend(1 + 2 * self.labels.len())?;

            let counts = cumulative(*stock);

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
                stock: *stock,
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

    fn finish(mut self) -> Option<Vec<Label>> {
        self.labels.sort_unstable_by(|a, b| {
            a.cost
                .total_cmp(&b.cost)
                .then_with(|| b.counts.cmp(&a.counts))
        });
        (!self.labels.is_empty()).then_some(self.labels)
    }
}

impl Model {
    fn solve(&self, stop: impl Fn() -> bool) -> Option<(Vec<Stock>, f64)> {
        let mut levels = vec![vec![Label {
            stock: self.start,
            parent: 0,
            cost: 0.,
            counts: cumulative(self.start),
        }]];

        for period in &self.periods {
            if stop() {
                return None;
            }
            let mut search = Frontier {
                period,
                labels: Vec::new(),
                work: 0,
                stop: &stop,
            };

            for (i, label) in levels.last()?.iter().enumerate() {
                search.advance(i, label)?;
            }
            levels.push(search.finish()?);
        }
        let cost = levels.last()?[0].cost;
        let mut parent = 0;
        let mut path = Vec::new();

        for level in levels[1..].iter().rev() {
            let label = &level[parent];
            path.push(label.stock);
            parent = label.parent;
        }
        path.reverse();
        Some((path, cost))
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    tol: f64,
    stop: impl Fn() -> bool,
) -> Option<(Incumbent, Option<f64>)> {
    if stop() {
        return None;
    }

    let model = Model::read(p, ids)?;
    let (path, lower) = model.solve(stop)?;
    let point = model.point(p, ids, tol, &path)?;
    Some((point, Some(lower)))
}

#[cfg(test)]
mod tests;
