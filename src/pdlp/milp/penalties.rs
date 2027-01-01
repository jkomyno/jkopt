//! Penalized inequalities with shared continuous variables.
//!
//! Split the smaller side of a conflict graph into paid and required
//! rows. Price disjoint portions of every penalty to bound each split.
//! The cheapest split is worth a restricted solve when the next lower
//! bound can rule out every other split.

use super::{Problem, bits, rounding::sum};

pub(super) mod groups;
mod rows;
#[cfg(test)]
mod tests;
pub(super) mod vertices;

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

    // A fourth row must be negative on every remaining positive
    // coordinate. Intersect the incidence lists 64 rows at a time,
    // keeping only later rows so the two switches are distinct.
    fn partners(self, neg: &[u64; 64], mut active: u64, word: usize, first: usize) -> u64 {
        if word == first / 64 {
            active &= !1u64 << (first % 64);
        }
        for feature in bits(self.positive) {
            active &= neg[feature];

            if active == 0 {
                break;
            }
        }
        active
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
    margin: f64,
    reversed: bool,
    terms: Signed,
    conflicts: u32,
}

// A single-coordinate row can move the cheapest vertex or force a
// payment. Tighten only with integral endpoints obtained exactly.
// The remaining constraints are still checked on the returned point.
fn bounds<const N: usize>(p: &Problem, axes: &[usize]) -> Option<([f64; N], [f64; N])> {
    let v = p.var_bounds();
    let b = p.row_bounds();
    let mut lo = [0.; N];
    let mut hi = [0.; N];

    for (k, &j) in axes.iter().enumerate() {
        lo[k] = v.lower()[j];
        hi[k] = v.upper()[j];
    }

    for i in 0..p.num_rows() {
        let ([j], [a]) = p.constraints().row(i) else {
            continue;
        };

        let Some(k) = axes.iter().position(|&id| id == *j as usize) else {
            continue;
        };

        let (left, right) = if *a < 0. {
            (b.upper()[i], b.lower()[i])
        } else {
            (b.lower()[i], b.upper()[i])
        };

        let exact = |x| super::units::quotient(x, *a).filter(|v| v.fract() == 0.);

        if let Some(x) = exact(left) {
            lo[k] = lo[k].max(x);
        }
        if let Some(x) = exact(right) {
            hi[k] = hi[k].min(x);
        }
        if lo[k] > hi[k] {
            return None;
        }
    }

    Some((lo, hi))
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
    // The callback can retire either endpoint once its price is
    // exhausted. When collecting constraints, keep both endpoints.
    fn pairs(
        &mut self,
        keep: u32,
        stop: &impl Fn() -> bool,
        mut found: impl FnMut(usize, usize) -> Option<(bool, bool)>,
    ) -> Option<()> {
        let mut active = [0u64; MAX_ROWS / 64];
        let mut neg = [[0u64; 64]; MAX_ROWS / 64];
        let words = self.right.len().div_ceil(64);

        for (u, a) in self.right.iter().enumerate() {
            if a.conflicts & keep != 0 {
                continue;
            }

            let bit = 1u64 << (u % 64);
            active[u / 64] |= bit;

            for feature in bits(a.terms.negative) {
                neg[u / 64][feature] |= bit;
            }
        }

        for i in bits(u64::from(keep)) {
            for j in bits(u64::from(keep) >> (i + 1)) {
                let left = self.left[i].terms.pair(self.left[i + 1 + j].terms);

                if stop() {
                    return None;
                }

                self.work = self.work.checked_sub(self.right.len())?;

                for (u, a) in self.right.iter().enumerate() {
                    if active[u / 64] & (1 << (u % 64)) == 0 {
                        continue;
                    }

                    let Some(need) = left.remaining(a.terms) else {
                        continue;
                    };

                    self.work = self.work.checked_sub(words)?;

                    'partners: for word in u / 64..words {
                        let eligible = need.partners(&neg[word], active[word], word, u);

                        for offset in bits(eligible) {
                            let v = 64 * word + offset;

                            if self.right[v].terms.positive & !need.negative != 0 {
                                continue;
                            }
                            let (retire_u, retire_v) = found(u, v)?;

                            if retire_v {
                                active[word] &= !(1 << offset);
                            }
                            if retire_u {
                                active[u / 64] &= !(1 << (u % 64));
                                break 'partners;
                            }
                        }
                    }
                }
            }
        }
        Some(())
    }

    // Only the chosen branch requires both left rows. Install its
    // conditional two-switch inequalities in the restricted LP alone.
    fn strengthen(&mut self, p: &Problem, stop: &impl Fn() -> bool) -> Option<Problem> {
        if self.mask.count_ones() < 2 {
            return None;
        }

        let mut edges = Vec::new();
        let limit = self.right.len();
        self.pairs(self.mask, stop, |u, v| {
            if edges.is_empty() {
                edges.reserve_exact(limit);
            }
            if edges.len() == limit {
                return None;
            }
            edges.push((u as u16, v as u16));
            Some((false, false))
        })?;

        edges.sort_unstable();
        edges.dedup();
        let extra = 2 * edges.len();
        let cuts = edges.into_iter().map(|(u, v)| {
            // The right side is sorted by original column. A paid bit
            // has value x or 1 - x. Their sum must be at least one.
            let pair = [self.right[usize::from(u)], self.right[usize::from(v)]];
            let cols = pair.map(|g| g.column as u32);
            let weights = pair.map(|g| if g.reversed { 1. } else { -1. });
            let rhs = f64::from(pair[0].reversed) + f64::from(pair[1].reversed) - 1.;
            (cols, weights, rhs)
        });
        let (a, b) = super::extend_upper(p, extra, cuts)?;
        p.with_linear_rows(a, b)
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

        let mut spare = [0.; MAX_ROWS];

        for (c, g) in spare.iter_mut().zip(self.right) {
            *c = g.price;
        }

        self.pairs(keep, stop, |u, v| {
            let (left, right) = spare.split_at_mut(v);
            charge(&mut price, &mut left[u], &mut right[0]);
            Some((left[u] == 0., right[0] == 0.))
        })?;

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
    let rows::Layout { side, base, .. } = rows::read(p, ids, gates, &stop)?;
    let (left, right) = gates.split_at(side);

    if right.iter().all(|g| g.conflicts == 0) {
        return None;
    }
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

    let mut problem = search.strengthen(p, &stop).unwrap_or_else(|| p.clone());

    if stop() {
        return None;
    }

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
