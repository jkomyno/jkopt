//! Construct a primal hint by fixing one column at a time in unsatisfied
//! equalities. All domain changes are private to this attempt.

use super::super::simplex::Simplex;
use super::Problem;

struct Dive<'a> {
    p: &'a Problem,
    simplex: &'a Simplex,
    lo: Vec<f64>,
    hi: Vec<f64>,
    dirty: Vec<usize>,
    queued: Vec<bool>,
    work: usize,
}

impl Dive<'_> {
    fn change(&mut self, j: usize, l: f64, h: f64) -> Option<()> {
        self.work = self.work.checked_sub(self.simplex.column_rows(j).len())?;
        self.lo[j] = l;
        self.hi[j] = h;

        for &row in self.simplex.column_rows(j) {
            let i = row as usize;

            if !self.queued[i] {
                self.queued[i] = true;
                self.dirty.push(i);
            }
        }
        Some(())
    }

    // At a row maximum, decreasing a positive term or increasing a
    // negative one spends one unit of lower-bound slack per unit moved.
    fn propagate(&mut self, stop: &impl Fn() -> bool) -> Option<()> {
        let p = self.p;
        let b = p.row_bounds();

        while let Some(i) = self.dirty.pop() {
            self.queued[i] = false;
            let (cols, values) = p.constraints().row(i);
            self.work = self.work.checked_sub(cols.len() + 1)?;

            if stop() {
                return None;
            }

            let (mut min, mut max) = (0., 0.);

            for (&j, &a) in cols.iter().zip(values) {
                let j = j as usize;

                if a > 0. {
                    min += self.lo[j];
                    max += self.hi[j];
                } else {
                    min -= self.hi[j];
                    max -= self.lo[j];
                }
            }
            let low = max - b.lower()[i].ceil();
            let high = b.upper()[i].floor() - min;

            if low < 0. || high < 0. {
                return None;
            }

            for (&j, &a) in cols.iter().zip(values) {
                let j = j as usize;
                let (l, h) = (self.lo[j], self.hi[j]);
                let (down, up) = if a > 0. { (low, high) } else { (high, low) };
                let (new_l, new_h) = (l.max(h - down), h.min(l + up));

                if new_l > new_h {
                    return None;
                }

                if l != new_l || h != new_h {
                    self.change(j, new_l, new_h)?;
                }
            }
        }
        Some(())
    }
}

pub(super) fn trial(
    p: &Problem,
    simplex: &Simplex,
    integers: &[usize],
    fixed: &[(u32, bool)],
    stop: impl Fn() -> bool,
) -> Option<Vec<f64>> {
    let (n, m) = (p.num_vars(), p.num_rows());
    let b = p.var_bounds();
    let r = p.row_bounds();
    let a = p.constraints();

    // The CSR row length is at most 2^32. Integer domains up to 2^20
    // keep every signed unit row sum exactly representable in f64.
    if integers.len() != n
        || p.objective().iter().all(|&c| c == 0.)
        || !b.lower().iter().all(|&v| v == 0.)
        || !b
            .upper()
            .iter()
            .all(|&v| v <= (1_u64 << 20) as f64 && v.fract() == 0.)
        || stop()
    {
        return None;
    }
    let mut seen = vec![false; n];

    if integers
        .iter()
        .any(|&j| std::mem::replace(&mut seen[j], true))
    {
        return None;
    }

    let mut degree = vec![0usize; n];
    let mut demand = false;

    for i in 0..m {
        let (cols, values) = a.row(i);

        if (i % 256 == 0 && stop()) || values.iter().any(|v| v.abs() != 1.) {
            return None;
        }
        if r.lower()[i] == r.upper()[i] {
            if r.lower()[i].fract() != 0. {
                return None;
            }
            demand |= r.lower()[i] > 1.;

            for &j in cols {
                degree[j as usize] += 1;
            }
        }
    }

    if !demand {
        return None;
    }

    let mut d = Dive {
        p,
        simplex,
        lo: b.lower().to_vec(),
        hi: b.upper().to_vec(),
        dirty: (0..m).collect(),
        queued: vec![true; m],
        work: a.nnz().saturating_add(m).saturating_mul(24),
    };

    for &(col, on) in fixed {
        let j = col as usize;
        let value = f64::from(on);

        if value < d.lo[j] || value > d.hi[j] {
            return None;
        }
        d.lo[j] = value;
        d.hi[j] = value;
    }
    // Prefer a column shared by many equalities, then the cheaper
    // direction. Processing in input order breaks remaining ties.
    d.propagate(&stop)?;

    for i in 0..m {
        if i % 256 == 0 && stop() {
            return None;
        }
        if r.lower()[i] != r.upper()[i] {
            continue;
        }
        let (cols, values) = a.row(i);

        loop {
            d.work = d.work.checked_sub(cols.len() + 1)?;
            let gap = r.lower()[i] - a.row_dot(i, &d.lo);

            if gap == 0. {
                break;
            }

            let j = cols
                .iter()
                .zip(values)
                .filter_map(|(&j, &a)| {
                    let j = j as usize;
                    (a * gap > 0. && d.lo[j] < d.hi[j]).then_some(j)
                })
                .max_by(|&j, &k| {
                    degree[j]
                        .cmp(&degree[k])
                        .then_with(|| {
                            (p.sense().sign() * p.objective()[k])
                                .total_cmp(&(p.sense().sign() * p.objective()[j]))
                        })
                        .then(k.cmp(&j))
                })?;

            let value = d.lo[j] + gap.abs().min(d.hi[j] - d.lo[j]);
            d.change(j, value, value)?;
            d.propagate(&stop)?;
        }
    }

    Some(d.lo)
}
