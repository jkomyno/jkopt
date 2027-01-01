//! Dual simplex for the residual capacities. Initially each shipment
//! takes one shortest path and each spare capacity is basic. Reduced
//! prices are nonnegative. Pivot only on negative basic amounts.
//!
//! The number of path alternatives can be much larger than the basis.
//! Read a column from a path mask and the order it serves. Only the
//! basis inverse and dual prices are stored, with a common determinant.

use super::super::integral::gcd;
use super::{Budget, Fleet, GOODS, LEGS, Paths, Shipment, indices};

const MAX: usize = GOODS + LEGS;

type Row = [i32; MAX];

#[derive(Clone, Copy)]
struct Column {
    id: usize,
    mask: u64,
    price: i128,
    step: i64,
}

struct Basis {
    ids: [usize; MAX],
    rhs: [i64; MAX],
    dual: [i128; MAX],
    inverse: [Row; MAX],
    n: usize,
    den: i64,
}

fn coefficient(row: &Row, mask: u64) -> i64 {
    indices(mask).map(|k| i64::from(row[k])).sum()
}

impl Basis {
    // Use Bland ordering on path columns followed by slack columns.
    // Basic columns can never have a negative pivot coefficient.
    fn entering(&self, r: usize, p: &Paths, rate: &[i128]) -> Option<Column> {
        let mut pick: Option<Column> = None;
        let mut offer = |id: usize, mask: u64, cost: i128| {
            let step = -coefficient(&self.inverse[r], mask);

            if step <= 0 {
                return false;
            }

            let price =
                cost * i128::from(self.den) - indices(mask).map(|k| self.dual[k]).sum::<i128>();

            if pick.is_none_or(|old| price * i128::from(old.step) < old.price * i128::from(step)) {
                pick = Some(Column {
                    id,
                    mask,
                    price,
                    step,
                });
            }

            price == 0
        };

        for (i, &unit) in rate.iter().enumerate() {
            let paths = p.options(i);
            let first = paths[0].count_ones();

            for (j, &path) in paths.iter().enumerate() {
                let mask = u64::from(path) | 1 << (p.count + i);
                let cost = unit * i128::from(path.count_ones() - first);

                if offer(p.offsets[i] + j, mask, cost) {
                    return pick;
                }
            }
        }

        for k in 0..p.count {
            if offer(p.paths.len() + k, 1 << k, 0) {
                break;
            }
        }

        pick
    }

    // Write U = d B^-1. For the entering path a let h = U a.
    // Replacing column r of B changes d to -h[r]. Integer minors
    // of the new basis give exact divisions by the old determinant.
    fn pivot(&mut self, r: usize, col: Column) -> Option<()> {
        let d = self.den;
        let p = col.step;

        if p > 1 << 20 {
            return None;
        }

        let pivot = self.inverse[r];

        for (y, &a) in self.dual[..self.n].iter_mut().zip(&pivot) {
            *y = (i128::from(p) * *y - col.price * i128::from(a)) / i128::from(d);

            if y.unsigned_abs() > 1 << 94 {
                return None;
            }
        }

        for i in 0..self.n {
            if i == r {
                continue;
            }
            let a = coefficient(&self.inverse[i], col.mask);

            if a == 0 && p == d {
                continue;
            }
            let rhs = (p as i128 * i128::from(self.rhs[i])
                + i128::from(a) * i128::from(self.rhs[r]))
                / i128::from(d);

            if rhs.unsigned_abs() > 1 << 41 {
                return None;
            }
            self.rhs[i] = rhs as i64;

            for (x, &y) in self.inverse[i][..self.n].iter_mut().zip(&pivot) {
                let value = (p * i64::from(*x) + a * i64::from(y)) / d;

                if value.unsigned_abs() > 1 << 20 {
                    return None;
                }

                *x = value as i32;
            }
        }

        for x in &mut self.inverse[r][..self.n] {
            *x = -*x;
        }
        self.rhs[r] = -self.rhs[r];
        self.den = p;
        self.ids[r] = col.id;
        Some(())
    }
}

impl Paths {
    pub(super) fn split(&self, f: &Fleet, b: &mut Budget<'_>) -> Option<Option<Shipment>> {
        if b.pivots == 0 {
            return None;
        }

        b.nodes = b.nodes.checked_sub(1)?;
        let n = f.orders.len() + self.count;
        b.spend(n * n)?;
        let mut t = Basis {
            ids: [0; MAX],
            rhs: [0; MAX],
            dual: [0; MAX],
            inverse: [[0; MAX]; MAX],
            n,
            den: 1,
        };

        let mut unit = 1i128;

        for (i, o) in f.orders.iter().enumerate() {
            let paths = self.options(i);
            let d = i64::from(o.size);

            if paths.last()?.count_ones() > paths[0].count_ones() {
                unit *= i128::from(d / gcd(d, (unit % i128::from(d)) as i64));

                if unit > 1 << 65 {
                    return None;
                }
            }
        }

        let mut rates = [0i128; GOODS];

        for k in 0..self.count {
            t.ids[k] = self.paths.len() + k;
            t.rhs[k] = i64::from(f.capacity);
            t.inverse[k][k] = 1;
        }
        for (i, o) in f.orders.iter().enumerate() {
            let row = self.count + i;
            let d = i64::from(o.size);
            t.rhs[row] = d;
            t.ids[row] = self.offsets[i];
            t.inverse[row][row] = 1;
            rates[i] = unit / i128::from(d);

            for k in indices(u64::from(self.options(i)[0])) {
                t.rhs[k] -= d;
                t.inverse[k][row] = -1;
            }
        }

        let mut stalled = 0;

        while let Some(r) = (0..n)
            .filter(|&i| t.rhs[i] < 0)
            .min_by_key(|&i| (if stalled < n { t.rhs[i] } else { 0 }, t.ids[i]))
        {
            b.spend(n * n + LEGS * self.paths.len())?;
            let Some(col) = t.entering(r, self, &rates[..f.orders.len()]) else {
                return Some(None);
            };

            b.pivots = b.pivots.checked_sub(1)?;

            if col.price > 0 {
                stalled = 0;
            } else {
                stalled += 1;
            }
            t.pivot(r, col)?;
        }

        // A basic solution uses at most one variable per basis row.
        // Return just these entries even for a very wide path set.
        let mut parts = [(0, 0); MAX];
        let mut count = 0;

        for i in 0..n {
            let j = t.ids[i];

            if j < self.paths.len() && t.rhs[i] != 0 {
                parts[count] = (j, u32::try_from(t.rhs[i]).ok()?);
                count += 1;
            }
        }
        Some(Some(self.collect(
            f,
            parts.into_iter().take(count),
            t.den as u32,
        )?))
    }
}
