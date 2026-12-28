//! Small instances can have several unfilled demand rows. Bound the
//! shortfall left by every suffix before trying either assignment.

use super::{Allocation, Problem, ROWS, integer};

pub(super) const MAX_ITEMS: usize = 20;

type Loads = [i32; ROWS];

struct Search<'a> {
    model: &'a Allocation,
    low: [Loads; MAX_ITEMS + 1],
    high: [Loads; MAX_ITEMS + 1],
    price: Loads,
    upper: Loads,
    best: i64,
    assignment: Option<u128>,
    visits: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Search<'_> {
    fn visit(&mut self, j: usize, remaining: Loads, mask: u128) -> Option<()> {
        self.visits += 1;

        if self.visits.is_multiple_of(1024) && (self.stop)() {
            return None;
        }

        let mut cost = 0;

        for (i, &r) in remaining[..self.model.rows.len()].iter().enumerate() {
            let need = r - self.high[j][i];

            if need > self.upper[i] || r < self.low[j][i] {
                return Some(());
            }
            cost += i64::from(need.max(0)) * i64::from(self.price[i]);
        }
        if cost >= self.best {
            return Some(());
        }
        if j == self.model.n {
            self.best = cost;
            self.assignment = Some(mask);
            return Some(());
        }

        let mut take = remaining;

        for (v, r) in take.iter_mut().zip(&self.model.rows) {
            *v -= r.a[j];
        }
        self.visit(j + 1, take, mask | (1 << j))?;

        if self.best > 0 {
            self.visit(j + 1, remaining, mask)?;
        }
        Some(())
    }
}

pub(super) fn minimize(model: &Allocation, p: &Problem, stop: &dyn Fn() -> bool) -> Option<u128> {
    let mut visit = Search {
        model,
        low: [[0; ROWS]; MAX_ITEMS + 1],
        high: [[0; ROWS]; MAX_ITEMS + 1],
        price: [0; ROWS],
        upper: [0; ROWS],
        best: i64::MAX,
        assignment: None,
        visits: 0,
        stop,
    };

    let mut totals = [0; ROWS];

    for (i, r) in model.rows.iter().enumerate() {
        totals[i] = r.rhs;

        if let Some(k) = r.slack {
            visit.price[i] = integer(p.objective()[k])?;
            visit.upper[i] = p.var_bounds().upper()[k] as i32;
        }

        for j in (0..model.n).rev() {
            visit.low[j][i] = visit.low[j + 1][i] + r.a[j].min(0);
            visit.high[j][i] = visit.high[j + 1][i] + r.a[j].max(0);
        }
    }
    visit.visit(0, totals, 0)?;
    visit.assignment
}
