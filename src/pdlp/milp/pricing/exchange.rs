//! Improve an incumbent with its switches fixed. A trade exchanges equal
//! amounts of two resources, preserving both resource totals. A final
//! column for unused local capacity allows a transfer in only one direction.

use super::Model;

#[derive(Clone, Copy, Default)]
struct Cell {
    value: f64,
    limit: f64,
    amount: f64,
}

fn trade(a: &mut [Cell], b: &mut [Cell]) -> bool {
    let mut buy = (f64::NEG_INFINITY, 0);
    let mut sell = (f64::INFINITY, 0);

    for (r, (x, y)) in a.iter().zip(b.iter()).enumerate() {
        let gain = x.value - y.value;

        if gain > buy.0 && x.limit > x.amount && y.amount > 0. {
            buy = (gain, r);
        }
        if gain < sell.0 && y.limit > y.amount && x.amount > 0. {
            sell = (gain, r);
        }
    }
    if buy.0 <= sell.0 + 1e-12 {
        return false;
    }

    let i = buy.1;
    let j = sell.1;
    let t = (a[i].limit - a[i].amount)
        .min(b[i].amount)
        .min(a[j].amount)
        .min(b[j].limit - b[j].amount);
    a[i].amount += t;
    b[i].amount -= t;
    a[j].amount -= t;
    b[j].amount += t;
    true
}

impl Model<'_> {
    pub(super) fn exchange(&self, x: &mut [f64], stop: impl Fn() -> bool) {
        let active = self
            .blocks
            .iter()
            .filter(|b| b.active(x))
            .collect::<Vec<_>>();
        let n = active.len();
        let m = self.capacities.len();

        if n < 2 || n * n * (m + 1) > 500_000 {
            return;
        }
        let mut table = vec![vec![Cell::default(); m + 1]; n];

        for (row, block) in table.iter_mut().zip(&active) {
            let mut free = block.full as f64;

            for item in &block.items {
                let cell = &mut row[item.resource];

                if cell.limit != 0. {
                    return;
                }
                cell.limit = item.weight as f64;
                cell.amount = x[item.col] * cell.limit;
                cell.value = item.profit as f64 / cell.limit;
                free -= cell.amount;
            }
            row[m].limit = block.full as f64 - block.minimum;
            row[m].amount = free.max(0.);
        }
        for _ in 0..8 {
            let mut improved = false;

            for i in 1..n {
                if stop() {
                    return;
                }

                let (before, after) = table.split_at_mut(i);

                for other in before {
                    improved |= trade(&mut after[0], other);
                }
            }
            if !improved {
                break;
            }
        }
        for (row, block) in table.iter().zip(active) {
            for item in &block.items {
                x[item.col] = row[item.resource].amount / item.weight as f64;
            }
            if let Some(j) = block.slack {
                x[j] = row[m].amount;
            }
        }
    }
}
