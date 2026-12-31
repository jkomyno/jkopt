//! Propagate bounded sums of binary literals before solving a child LP.

use super::{Problem, rounding::quotient};

pub(super) mod cover;
mod packed;
mod selection;

pub(super) use packed::solve;
pub(super) use selection::{Outcome, capped, select};

struct Row {
    index: usize,
    min: usize,
    max: usize,
}

#[derive(Default)]
pub(super) struct Rules {
    rows: Vec<Row>,
}

impl Rules {
    pub fn read(p: &Problem, ids: &[usize], lo: &[f64], hi: &[f64]) -> Self {
        let mut binary = vec![false; lo.len()];

        for &j in ids {
            binary[j] = (lo[j] == 0. || lo[j] == 1.) && (hi[j] == 0. || hi[j] == 1.);
        }

        let mut rows = Vec::new();

        for i in 0..p.num_rows() {
            let (cols, a) = p.constraints().row(i);

            if !(2..=64).contains(&cols.len())
                || a[0] == 0.
                || !cols.iter().all(|&j| binary[j as usize])
                || !a.iter().all(|v| v.abs() == a[0].abs())
            {
                continue;
            }

            // Replacing -x by (1-x)-1 translates the integer sum by
            // the number of negative coefficients.
            let unit = a[0].abs();
            let neg = a.iter().filter(|&&v| v < 0.).count() as f64;
            let (l, u) = (p.row_bounds().lower()[i], p.row_bounds().upper()[i]);
            let min = if l.is_finite() {
                quotient(l, unit).0.ceil() + neg
            } else {
                0.
            };

            let max = if u.is_finite() {
                quotient(u, unit).1.floor() + neg
            } else {
                cols.len() as f64
            };

            if min <= max
                && min <= cols.len() as f64
                && max >= 0.
                && (min > 0. || max < cols.len() as f64)
            {
                rows.push(Row {
                    index: i,
                    min: min.max(0.) as usize,
                    max: max.min(cols.len() as f64) as usize,
                });
            }
        }

        Self { rows }
    }

    pub fn propagate(&self, p: &Problem, lo: &mut [f64], hi: &mut [f64]) -> bool {
        for _ in 0..4 {
            let mut changed = false;

            for row in &self.rows {
                let (cols, a) = p.constraints().row(row.index);
                let mut ones = 0;
                let mut free = 0_u64;

                for (k, (&j, &v)) in cols.iter().zip(a).enumerate() {
                    let j = j as usize;

                    if lo[j] != hi[j] {
                        free |= 1 << k;
                    } else {
                        ones += usize::from((lo[j] == 1.) == (v > 0.));
                    }
                }
                let possible = ones + free.count_ones() as usize;

                if ones > row.max || possible < row.min {
                    return false;
                }

                if ones == row.max || possible == row.min {
                    while free != 0 {
                        let k = free.trailing_zeros() as usize;
                        free &= free - 1;
                        let j = cols[k] as usize;
                        let x = f64::from((a[k] > 0.) == (possible == row.min));
                        lo[j] = x;
                        hi[j] = x;
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn signed_sums_preserve_all_completions_of_every_partial_assignment() {
        let lo = [0.; 6];
        let hi = [1.; 6];
        let p = Problem::minimize(
            vec![1.; 6],
            Csr::from_triplets(
                3,
                6,
                [
                    (0, 0, 0.25),
                    (0, 1, -0.25),
                    (0, 2, 0.25),
                    (1, 2, -2.),
                    (1, 3, 2.),
                    (1, 4, 2.),
                    (2, 4, -1.),
                    (2, 5, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![-0.125, 0., -1.], vec![0.375, 0., f64::INFINITY]).unwrap(),
            Bounds::new(lo.to_vec(), hi.to_vec()).unwrap(),
        )
        .unwrap();
        let rules = Rules::read(&p, &[0, 1, 2, 3, 4, 5], &lo, &hi);
        assert_eq!(rules.rows.len(), 3);
        let mut rejected = 0;
        let mut tightened = 0;

        for mut mask in 0..3_usize.pow(6) {
            let (mut l, mut u) = (lo, hi);

            for j in 0..6 {
                match mask % 3 {
                    1 => l[j] = 1.,
                    2 => u[j] = 0.,
                    _ => {}
                }
                mask /= 3;
            }
            let before = (l, u);
            let possible = rules.propagate(&p, &mut l, &mut u);
            rejected += usize::from(!possible);
            tightened += usize::from(possible && (l, u) != before);

            for bits in 0..64 {
                let x = std::array::from_fn::<_, 6, _>(|j| f64::from((bits >> j) & 1));

                if (0..6).all(|j| (before.0[j]..=before.1[j]).contains(&x[j]))
                    && (0..3).all(|i| {
                        (p.row_bounds().lower()[i]..=p.row_bounds().upper()[i])
                            .contains(&p.constraints().row_dot(i, &x))
                    })
                {
                    assert!(possible);
                    assert!((0..6).all(|j| (l[j]..=u[j]).contains(&x[j])));
                }
            }
        }
        assert!(rejected > 0 && tightened > 0);
    }
}
