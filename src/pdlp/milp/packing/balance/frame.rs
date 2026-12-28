//! Integer-programming reformulation of the customer allocation equalities.
//! Rows are changes in allocations, with the corresponding change of
//! demand appended. Start with a unit change for every customer. Only
//! use integer row additions and swaps, so all integer allocations remain
//! representable in the new coordinates.

use super::{Allocation, MAX, ROWS};

const N: usize = MAX + ROWS;

type Move = [i32; N];
type Work = [f64; N];

fn add(a: &mut Move, b: &Move, v: i32) -> Option<()> {
    for (x, &y) in a.iter_mut().zip(b) {
        *x = (i64::from(*x) + i64::from(y) * i64::from(v))
            .try_into()
            .ok()?;
    }
    Some(())
}

struct Factor {
    mu: Vec<Work>,
    norm: Work,
}

impl Factor {
    fn new(rows: &[Move], n: usize) -> Option<Self> {
        let mut unit = vec![[0.; N]; rows.len()];

        let mut mu = vec![[0.; N]; rows.len()];
        let mut norm = [0.; N];

        for (i, row) in rows.iter().enumerate() {
            let mut r = row.map(f64::from);

            for v in &mut r[n..] {
                *v *= 2048.;
            }

            for (j, u) in unit[..i].iter().enumerate() {
                let c = r.iter().zip(u).map(|(x, y)| x * y).sum::<f64>() / norm[j];
                mu[i][j] = c;

                for (v, &w) in r.iter_mut().zip(u) {
                    *v -= c * w;
                }
            }
            unit[i] = r;
            norm[i] = r.iter().map(|x| x * x).sum();

            if norm[i] < 1e-8 || !norm[i].is_finite() {
                return None;
            }
        }

        Some(Self { mu, norm })
    }

    fn subtract(&mut self, rows: &mut [Move], i: usize, j: usize) -> Option<()> {
        let q = self.mu[i][j].round();

        if q == 0. {
            return Some(());
        }
        if !q.is_finite() || q.abs() > 1e8 {
            return None;
        }

        let other = rows[j];
        add(&mut rows[i], &other, -(q as i32))?;

        for l in 0..j {
            self.mu[i][l] -= q * self.mu[j][l];
        }
        self.mu[i][j] -= q;
        Some(())
    }

    fn swap(&mut self, k: usize, s: f64) {
        let t = self.mu[k][k - 1];
        let q = t * self.norm[k - 1] / s;
        self.norm[k] *= self.norm[k - 1] / s;
        self.norm[k - 1] = s;
        self.mu[k][k - 1] = q;
        let (left, right) = self.mu.split_at_mut(k);
        left[k - 1][..k - 1].swap_with_slice(&mut right[0][..k - 1]);

        for row in &mut right[1..] {
            let z = row[k - 1] - t * row[k];
            row[k - 1] = row[k] + q * z;
            row[k] = z;
        }
    }
}

// Standard LLL preprocessing of the integer program. The floating
// decisions influence search order only. Check separation of the
// demand equations exactly after the transformations.
fn shorten(rows: &mut [Move], n: usize, stop: &impl Fn() -> bool) -> Option<()> {
    let mut f = Factor::new(rows, n)?;
    let mut k = 1;
    let mut count = 0;

    while k < rows.len() {
        if count % 256 == 0 && (count > 50000 || stop()) {
            return None;
        }
        count += 1;
        f.subtract(rows, k, k - 1)?;
        let s = f.norm[k] + f.mu[k][k - 1].powi(2) * f.norm[k - 1];

        if s < 0.999 * f.norm[k - 1] {
            if s < 1e-8 {
                return None;
            }
            f.swap(k, s);
            rows.swap(k, k - 1);
            k = k.saturating_sub(1).max(1);
        } else {
            for j in (0..k - 1).rev() {
                f.subtract(rows, k, j)?;
            }
            k += 1;
        }
    }
    Some(())
}

// Bring the remaining demand block to the identity with integer
// row operations. If a pivot is missing or nonunit, fall back.
// Afterwards each integer allocation with load b has the form
// sum b[i]*start[i] + sum z[j]*steps[j] for integer z.
fn loads(rows: &mut [Move], n: usize) -> Option<()> {
    for i in 0..rows.len() {
        let j = n + i;

        for k in i + 1..rows.len() {
            while rows[k][j] != 0 {
                let b = rows[k];
                let v = rows[i][j].checked_div(b[j])?.checked_neg()?;
                add(&mut rows[i], &b, v)?;
                rows.swap(i, k);
            }
        }

        if rows[i][j] == -1 {
            for v in &mut rows[i] {
                *v = v.checked_neg()?;
            }
        }
        if rows[i][j] != 1 {
            return None;
        }
        let r = rows[i];

        for (k, v) in rows.iter_mut().enumerate() {
            if i != k {
                add(v, &r, v[j].checked_neg()?)?;
            }
        }
    }
    Some(())
}

pub(super) struct Frame {
    pub(super) steps: Vec<Move>,
    pub(super) start: Vec<Move>,
}

impl Frame {
    pub(super) fn build(p: &Allocation, stop: &impl Fn() -> bool) -> Option<Self> {
        let n = p.n;
        let d = n - p.rows.len();

        let mut rows = vec![[0; N]; n];

        for (i, row) in rows.iter_mut().enumerate() {
            row[i] = 1;

            for (j, r) in p.rows.iter().enumerate() {
                row[n + j] = r.a[i];
            }
        }
        shorten(&mut rows, n, stop)?;

        if rows[..d].iter().any(|r| r[n..].iter().any(|&v| v != 0)) {
            return None;
        }
        let mut start = rows.split_off(d);
        loads(&mut start, n)?;

        for _ in 0..2 {
            rows.reverse();
            shorten(&mut rows, n, stop)?;
        }
        Some(Self { steps: rows, start })
    }
}
