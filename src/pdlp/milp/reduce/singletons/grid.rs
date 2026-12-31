//! When a private column cannot absorb its equality residual, move
//! unpriced continuous variables by whole binary steps. Rebuild a
//! point only. These equations never contribute to a dual bound.
//!
//! In a row a·x + b*y = h, adjacent y values near the projection
//! change the activity by |b| ulp(y) = f*t, with f odd and t a
//! power of two. Give each x a step so every change a[j]*step[j]
//! is an integer multiple of t. The missing activity in ticks then
//! fixes the sum of those changes modulo f. Satisfying several such
//! rows together can take much smaller moves than rounding each
//! coordinate independently. Across a change of exponent the step
//! model may be wrong. Always rebuild and check the actual rows.

use super::{Problem, Singleton};
use crate::pdlp::milp::{certificate::activity_minus, integral::gcd, row_distance, units::parts};

const WIDTH: usize = 64;
const CAP: usize = 4096;

fn spacing(x: f64) -> f64 {
    x.abs().next_up() - x.abs()
}

// Each diagonal is a divisor of a single prime power m <= 63.
// Store residues in bytes. At most 64 columns and one right side
// fit in 4,160 bytes, independent of the number of input rows.
struct Basis {
    rows: [[u8; WIDTH + 1]; WIDTH],
    n: usize,
    m: i64,
}

impl Basis {
    fn new(n: usize, m: i64) -> Self {
        Self {
            rows: [[0; WIDTH + 1]; WIDTH],
            n,
            m,
        }
    }

    fn insert(&mut self, r: &mut [i64]) -> Option<()> {
        let n = self.n;
        let m = self.m;

        for (k, row) in self.rows[..n].iter_mut().enumerate() {
            let c = r[k];

            if c == 0 {
                continue;
            }

            let old = i64::from(row[k]);

            if old == 0 || c % old != 0 {
                // All divisors of m are nested. The new pivot divides
                // the old one. Keep the stronger equation and eliminate
                // its variable from the displaced row.
                let d = gcd(c, m);
                let inv = (1..m).find(|u| c * u % m == d)?;

                for (b, v) in row[k..=n].iter_mut().zip(&mut r[k..=n]) {
                    let prev = i64::from(*b);
                    *b = (*v * inv % m) as u8;
                    *v = prev;
                }

                if old == 0 && d == 1 {
                    return Some(());
                }
            }

            // If d was inserted in an empty slot, carry (m/d) times
            // this equation forward. That enforces divisibility of the
            // tail by d when solving for the remaining variables.
            let d = i64::from(row[k]);
            let scale = if r[k] == 0 { m / d } else { r[k] / d };

            for (v, &b) in r[k..=n].iter_mut().zip(&row[k..=n]) {
                *v = (*v - scale * i64::from(b)).rem_euclid(m);
            }
        }
        (r[n] == 0).then_some(())
    }

    fn solve(&self, shift: &mut [i64], stride: i64) -> Option<()> {
        let mut inc = [0i64; WIDTH];
        let n = self.n;

        for k in (0..n).rev() {
            let row = &self.rows[k];
            let d = i64::from(row[k]);

            if d == 0 {
                continue;
            }

            let mut rhs = i64::from(row[n]);

            for (&b, &v) in row[k + 1..n].iter().zip(&inc[k + 1..n]) {
                rhs -= i64::from(b) * v;
            }
            if rhs % d != 0 {
                return None;
            }
            inc[k] = rhs.rem_euclid(self.m) / d;
            shift[k] += stride * inc[k];
        }
        Some(())
    }
}

struct Grid<'a> {
    slots: [u8; CAP],
    columns: [u16; WIDTH],
    unit: [f64; WIDTH],
    n: usize,
    p: &'a Problem,
    pivots: &'a [Singleton],
    prices: &'a [f64],
}

impl<'a> Grid<'a> {
    fn new(
        p: &'a Problem,
        ids: impl Iterator<Item = usize>,
        pivots: &'a [Singleton],
        prices: &'a [f64],
        x: &[f64],
    ) -> Option<Self> {
        let mut g = Self {
            slots: [u8::MAX; CAP],
            columns: [0; WIDTH],
            unit: [0.; WIDTH],
            n: 0,
            p,
            pivots,
            prices,
        };

        for j in ids {
            g.slots[j] = 0;
        }
        for pivot in pivots {
            g.slots[pivot.column] = 0;
        }

        let vars = p.var_bounds();

        for (j, &value) in x.iter().enumerate() {
            if g.slots[j] == 0 || prices[j] != 0. || vars.lower()[j] == vars.upper()[j] {
                g.slots[j] = u8::MAX;
                continue;
            }

            if g.n == WIDTH {
                return None;
            }
            g.slots[j] = g.n as u8;
            g.columns[g.n] = j as u16;
            g.unit[g.n] = spacing(value);
            g.n += 1;
        }
        (g.n > 0).then_some(g)
    }

    fn propose(&mut self, x: &[f64]) -> Option<[f64; WIDTH]> {
        let mut powers = [0u8; 64];
        let mut tags = [0u8; CAP];

        for pivot in self.pivots {
            if self.prices[pivot.column] != 0. {
                continue;
            }

            let i = pivot.row;
            let jump = pivot.coefficient.abs() * spacing(x[pivot.column]);

            if !jump.is_normal() {
                continue;
            }
            let (factor, _) = parts(jump);
            let (js, vs) = self.p.constraints().row(i);

            if !js.iter().any(|&j| self.slots[j as usize] != u8::MAX) {
                continue;
            }

            let tick = jump / factor as f64;
            // A change of row units multiplies every tick by
            // the same odd factor. Remove that common part before
            // testing the cap on the reduced equation.
            let mut common = factor;

            for (&j, &a) in js.iter().zip(vs) {
                let k = self.slots[j as usize] as usize;

                if k < self.n && a != 0. {
                    if !a.is_normal() {
                        return None;
                    }
                    let (odd, _) = parts(a);
                    if common > 1 {
                        common = gcd(common, odd);
                    }
                    let u = tick * (odd as f64 / a.abs());
                    self.unit[k] = self.unit[k].max(u);
                }
            }

            let factor = factor / common;
            if factor >= 64 {
                return None;
            }
            if factor > 1 {
                tags[i] = factor as u8;
                factors(factor as u8, &mut powers);
            }
        }

        let mut shift = [0i64; WIDTH];
        let mut stride = 1i64;

        for &power in &powers {
            if power == 0 {
                continue;
            }
            let m = i64::from(power);

            // Each correction is a multiple of the previous stride
            // and keeps the earlier rows aligned.
            if stride * m >= 1 << 30 {
                return None;
            }
            self.correct(x, &tags, &mut shift, stride, m)?;
            stride *= m;
        }

        if shift[..self.n].iter().all(|&d| d == 0) {
            return None;
        }
        let vars = self.p.var_bounds();
        let mut moves = [0.; WIDTH];

        for (k, &column) in self.columns[..self.n].iter().enumerate() {
            let j = column as usize;

            if shift[k] == 0 {
                moves[k] = x[j];
                continue;
            }

            let valid = |&v: &f64| v.is_finite() && v >= vars.lower()[j] && v <= vars.upper()[j];
            moves[k] = [shift[k], shift[k] - stride]
                .map(|d| x[j] + d as f64 * self.unit[k])
                .into_iter()
                .filter(valid)
                .min_by(|a, b| (x[j] - a).abs().total_cmp(&(x[j] - b).abs()))?;
        }

        Some(moves)
    }

    fn correct(
        &self,
        x: &[f64],
        tags: &[u8],
        shift: &mut [i64],
        stride: i64,
        m: i64,
    ) -> Option<()> {
        let n = self.n;
        let mut basis = Basis::new(n, m);

        for pivot in self.pivots {
            let i = pivot.row;
            let f = i64::from(tags[i]);

            if f == 0 {
                continue;
            }
            let shared = gcd(m, f);

            if shared == 1 {
                continue;
            }
            // Scale the row to modulus m. A correction is measured in
            // units of stride with the previous shift already applied.
            let weight = m / shared;
            let tick = pivot.coefficient.abs() * spacing(x[pivot.column]) / f as f64;
            let miss = -activity_minus(self.p, i, x, self.p.row_bounds().lower()[i]);
            let need = miss / tick;

            if !need.is_finite() || need.fract() != 0. || need.abs() >= 1.0e9 {
                return None;
            }

            let mut r = [0i64; WIDTH + 1];
            r[n] = need as i64 * weight;
            let (cols, vs) = self.p.constraints().row(i);

            for (&j, &a) in cols.iter().zip(vs) {
                let k = self.slots[j as usize] as usize;

                if k < n {
                    let c = (a * self.unit[k]) / tick;

                    if c.fract() != 0. || c.abs() > 1.0e15 {
                        return None;
                    }
                    let v = (c as i64 % m) * weight % m;
                    r[n] -= v * shift[k];
                    r[k] = (v * stride).rem_euclid(m);
                }
            }
            r[n] = r[n].rem_euclid(m);
            basis.insert(&mut r)?;
        }
        basis.solve(shift, stride)
    }

    fn swap(&self, x: &mut [f64], values: &mut [f64]) {
        for (&j, v) in self.columns[..self.n].iter().zip(values) {
            std::mem::swap(&mut x[j as usize], v);
        }
        for pivot in self.pivots {
            if self.prices[pivot.column] == 0. {
                pivot.restore(self.p, x, self.prices, None);
            }
        }
    }
}

// Track one maximal power per prime. The bounded factors keep
// trial division small even for rows with many distinct units.
fn factors(mut odd: u8, powers: &mut [u8; 64]) {
    let mut prime = 3;

    while odd > 1 {
        let mut power = 1u8;

        while odd.is_multiple_of(prime) {
            odd /= prime;
            power *= prime;
        }

        if power > 1 {
            let high = &mut powers[prime as usize];
            *high = (*high).max(power);
        }

        prime += 2;
    }
}

pub(in crate::pdlp::milp::reduce) fn align(
    p: &Problem,
    ids: impl Iterator<Item = usize>,
    pivots: &[Singleton],
    prices: &[f64],
    x: &mut [f64],
) {
    if p.num_vars() > CAP || p.num_rows() > CAP || p.constraints().nnz() > 32_768 {
        return;
    }
    let Some(mut grid) = Grid::new(p, ids, pivots, prices, x) else {
        return;
    };
    let Some(mut proposed) = grid.propose(x) else {
        return;
    };
    // The swap saves the old values in the same scratch array.
    // Rebuilding the private slacks again rolls back a failed trial.
    grid.swap(x, &mut proposed);

    let b = p.row_bounds();

    if (0..p.num_rows()).any(|i| {
        p.constraints()
            .row(i)
            .0
            .iter()
            .any(|&j| grid.slots[j as usize] != u8::MAX)
            && row_distance(p, x, i, b.lower()[i], b.upper()[i]) != 0.
    }) {
        grid.swap(x, &mut proposed);
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Bounds, Csr, project};
    use super::*;

    #[test]
    fn small_rows_match_enumeration_with_nonunit_diagonals() {
        for m in [3i64, 5, 7, 9, 25, 27, 49] {
            for i in 0..192 {
                let mut seed = i as u32 + 1;
                let rows: [[i64; 3]; 3] = std::array::from_fn(|_| {
                    std::array::from_fn(|_| {
                        seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                        i64::from(seed >> 8) % m
                    })
                });

                let matches =
                    |x: i64, y: i64| rows.iter().all(|&[a, b, c]| (a * x + b * y) % m == c);

                let exists = (0..m).any(|x| (0..m).any(|y| matches(x, y)));

                for first in 0..3 {
                    let mut basis = Basis::new(2, m);
                    let mut shift = [0; 2];
                    let solved = (0..3).all(|k| {
                        let mut row = rows[(first + k) % 3];
                        basis.insert(&mut row).is_some()
                    }) && basis.solve(&mut shift, 1).is_some();
                    assert_eq!(solved, exists, "{m} {rows:?}");
                    assert!(!solved || matches(shift[0], shift[1]));
                }
            }
        }
    }

    #[test]
    fn align_large_slacks_together_or_restore_the_original_point() {
        let base = 2f64.powi(27);
        let step = base.next_up() - base;

        for side in [0., 1.] {
            for unit in [-97., -0.5, 1., 8., 257.] {
                // Both rows need the same displacement of t in
                // units of 2^-25. 2^25 leaves remainder 2 modulo 15.
                let p = Problem::minimize(
                    vec![0., -1., 0., 0.],
                    Csr::from_triplets(
                        3,
                        4,
                        [
                            (0, 0, unit),
                            (0, 1, -2. * unit),
                            (0, 2, 3. * unit),
                            (1, 0, 1.),
                            (1, 1, 3.),
                            (1, 3, 5.),
                            (2, 0, 1.),
                        ],
                    )
                    .unwrap(),
                    Bounds::new(
                        vec![(3. * base - 1.) * unit, 5. * base + 4., f64::NEG_INFINITY],
                        vec![(3. * base - 1.) * unit, 5. * base + 4., side],
                    )
                    .unwrap(),
                    Bounds::new(vec![0.; 4], vec![1., 1., f64::INFINITY, f64::INFINITY]).unwrap(),
                )
                .unwrap();
                let reduced = project(&p, &[1], || false).unwrap();
                let x = reduced.expand(&p, vec![0., 1.]);

                if side == 0. {
                    assert_eq!(x, [0., 1., base + 1. / 3., base + 1. / 5.]);
                    continue;
                }

                assert_eq!(&x[..2], &[2. * step, 1.]);

                for i in 0..2 {
                    assert_eq!(activity_minus(&p, i, &x, p.row_bounds().lower()[i]), 0.);
                }
            }
        }
    }
}
