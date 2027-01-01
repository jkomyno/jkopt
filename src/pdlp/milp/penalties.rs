//! Penalized inequalities with shared continuous variables.
//!
//! Split the smaller side of a conflict graph into paid and required
//! rows. Price disjoint portions of every penalty to bound each split.
//! The cheapest split is worth a restricted solve when the next lower
//! bound can rule out every other split.

use super::{Problem, bits, rounding::sum};

mod rows;
#[cfg(test)]
mod tests;

const MAX_LEFT: usize = 32;
const MAX_ROWS: usize = 512;

#[derive(Default, Clone, Copy)]
struct Signed {
    positive: u64,
    negative: u64,
}

impl Signed {
    // All coordinates are nonnegative. If the two left sides
    // sum to a nonpositive vector they cannot both be positive.
    fn opposes(self, other: Self) -> bool {
        self.positive & !other.negative == 0 && other.positive & !self.negative == 0
    }

    fn pair(self, other: Self) -> Pair {
        Pair {
            single: Self {
                positive: (self.positive & !other.negative) | (other.positive & !self.negative),
                negative: (self.negative & !other.positive) | (other.negative & !self.positive),
            },
            double: Self {
                positive: self.positive & other.positive,
                negative: self.negative & other.negative,
            },
        }
    }
}

#[derive(Clone, Copy)]
struct Pair {
    // Coordinate masks at magnitude at least one, then two.
    single: Signed,
    double: Signed,
}

impl Pair {
    // At most one further unit can be subtracted in each coordinate.
    // Once three rows leave two positive units, no fourth can suffice.
    // Otherwise only their signs matter for testing every fourth row.
    fn remaining(self, third: Signed) -> Option<Signed> {
        if self.double.positive & !third.negative != 0 || self.single.positive & third.positive != 0
        {
            return None;
        }
        Some(Signed {
            positive: self.double.positive
                | (self.single.positive & !third.negative)
                | (third.positive & !self.single.negative),
            negative: self.double.negative
                | (self.single.negative & !third.positive)
                | (third.negative & !self.single.positive),
        })
    }
}

#[derive(Default, Clone, Copy)]
struct Gate {
    column: usize,
    price: f64,
    reversed: bool,
    terms: Signed,
    conflicts: u32,
}

fn charge(total: &mut f64, a: &mut f64, b: &mut f64) {
    let price = a.min(*b);
    *total = sum(*total, price).0;
    *a = sum(*a, -price).0;
    *b = sum(*b, -price).0;
}

struct Search<'a> {
    left: &'a [Gate],
    right: &'a [Gate],
    best: f64,
    other: f64,
    mask: u32,
    work: usize,
}

impl Search<'_> {
    // Once two rows must hold, two rows on the other side can
    // conflict even when all four cross pairs were compatible.
    fn pairs(&mut self, keep: u32, mut total: f64, stop: &impl Fn() -> bool) -> Option<f64> {
        let mut price = [0.; MAX_ROWS];

        for (x, row) in price.iter_mut().zip(self.right) {
            if row.conflicts & keep == 0 {
                *x = row.price;
            }
        }

        for i in bits(u64::from(keep)) {
            for j in bits(u64::from(keep) >> (i + 1)) {
                let left = self.left[i].terms.pair(self.left[i + 1 + j].terms);

                if stop() {
                    return None;
                }

                for (u, a) in self.right.iter().enumerate() {
                    if price[u] == 0. {
                        continue;
                    }
                    let Some(need) = left.remaining(a.terms) else {
                        continue;
                    };
                    self.work = self.work.checked_sub(self.right.len() - u)?;
                    let (p, rest) = price[u..].split_first_mut()?;

                    for (q, b) in rest.iter_mut().zip(&self.right[u + 1..]) {
                        if *q > 0. && need.opposes(b.terms) {
                            charge(&mut total, p, q);

                            if *p == 0. {
                                break;
                            }
                        }
                    }
                }
            }
        }
        Some(total)
    }

    // Pay compulsory rows first. Each remaining conflicting pair
    // lets us charge the smaller unspent price to the lower bound.
    // The branch order uses ordinary sums and cannot prune a case.
    fn visit(&mut self, keep: u32, free: u32, stop: &impl Fn() -> bool) -> Option<()> {
        self.work = self.work.checked_sub(self.left.len() * self.right.len())?;

        if stop() {
            return None;
        }

        let mut left = [0.; MAX_LEFT];
        let mut delta = [0.; MAX_LEFT];
        let mut price = 0.;

        for (i, row) in self.left.iter().enumerate() {
            if (free | keep) & (1 << i) == 0 {
                price = sum(price, row.price).0;
            }
            left[i] = row.price;
            delta[i] = row.price;
        }

        for row in self.right {
            if row.conflicts & keep != 0 {
                price = sum(price, row.price).0;
                continue;
            }

            let mut available = row.price;

            for i in bits(u64::from(row.conflicts & free)) {
                delta[i] -= row.price;

                if available > 0. && left[i] > 0. {
                    charge(&mut price, &mut left[i], &mut available);
                }
            }
        }

        if price >= self.other {
            return Some(());
        }

        if let Some(i) =
            bits(u64::from(free)).max_by(|&i, &j| delta[i].abs().total_cmp(&delta[j].abs()))
        {
            let bit = 1 << i;
            let first = if delta[i] > 0. { keep | bit } else { keep };
            self.visit(first, free ^ bit, stop)?;
            return self.visit(first ^ bit, free ^ bit, stop);
        }

        price = self.pairs(keep, price, stop)?;

        if price < self.best {
            self.other = self.best;
            self.best = price;
            self.mask = keep;
        } else {
            self.other = self.other.min(price);
        }
        Some(())
    }
}

pub(super) struct Split {
    pub problem: Problem,
    pub floor: f64,
    pub outside: f64,
}

pub(super) fn split(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Split> {
    if !(4..=MAX_ROWS).contains(&ids.len())
        || ids.len() == p.num_vars()
        || p.num_vars() > rows::COLUMNS
        || p.num_rows() < ids.len()
        || p.num_rows() > 4096
        || p.constraints().nnz() > 65536
        || p.quadratic().is_some()
        || !p.cones().is_empty()
        || stop()
    {
        return None;
    }

    let mut store = [Gate::default(); MAX_ROWS];
    let gates = &mut store[..ids.len()];
    let (side, base) = rows::read(p, ids, gates, &stop)?;
    let (left, right) = gates.split_at(side);
    let mut search = Search {
        left,
        right,
        best: f64::INFINITY,
        other: f64::INFINITY,
        mask: 0,
        work: 1 << 26,
    };
    search.visit(0, u32::MAX >> (32 - side), &stop)?;
    let floor = sum(base, search.best).0;
    let outside = sum(base, search.other).0;

    if !(floor.is_finite() && outside.is_finite() && floor < outside) || stop() {
        return None;
    }

    let mut problem = p.clone();
    problem.update_binary_bounds(
        left.iter()
            .enumerate()
            .map(|(i, row)| {
                let paid = search.mask & (1 << i) == 0;
                (row.column, Some(paid != row.reversed))
            })
            .chain(
                right
                    .iter()
                    .filter(|row| row.conflicts & search.mask != 0)
                    .map(|row| (row.column, Some(!row.reversed))),
            ),
    );

    Some(Split {
        problem,
        floor,
        outside,
    })
}
