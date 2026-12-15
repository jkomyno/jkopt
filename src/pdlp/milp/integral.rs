//! Root cuts and disjunctions valid on integer columns.

use super::{Bounds, Problem};
use std::collections::{BTreeMap, BTreeSet};

// A bounded dense elimination keeps the inner loop contiguous. Each XOR
// combines 512 coefficients, including those beyond the first machine word.
const WIDTH: usize = 512;

#[derive(Clone, Copy, Default)]
struct Equation {
    bits: [u64; WIDTH / 64],
    rhs: bool,
}

impl Equation {
    fn contains(&self, j: usize) -> bool {
        self.bits[j / 64] & (1 << (j % 64)) != 0
    }

    fn add(&mut self, other: &Self) {
        for (a, b) in self.bits.iter_mut().zip(other.bits) {
            *a ^= b;
        }
        self.rhs ^= other.rhs;
    }
}

fn reduce(rows: &mut [Equation], lo: &mut [f64], hi: &mut [f64]) -> Option<()> {
    let mut rank = 0;

    for j in 0..lo.len() {
        let Some(k) = rows[rank..].iter().position(|row| row.contains(j)) else {
            continue;
        };
        rows.swap(rank, rank + k);
        let pivot = rows[rank];

        for (i, row) in rows.iter_mut().enumerate() {
            if i != rank && row.contains(j) {
                row.add(&pivot);
            }
        }

        rank += 1;
    }
    for row in rows {
        let mut first = None;

        for (k, &bits) in row.bits.iter().enumerate() {
            if bits != 0 {
                if first.is_some() || !bits.is_power_of_two() {
                    first = Some(WIDTH);
                    break;
                }
                first = Some(64 * k + bits.trailing_zeros() as usize);
            }
        }
        match first {
            None if row.rhs => return None,
            Some(j) if j < WIDTH => {
                if ((lo[j] as i64 & 1) != 0) != row.rhs {
                    lo[j] += 1.;
                }
                if ((hi[j] as i64 & 1) != 0) != row.rhs {
                    hi[j] -= 1.;
                }
                if lo[j] > hi[j] {
                    return None;
                }
            }
            _ => {}
        }
    }
    Some(())
}

// Wide systems store only odd coefficients. Charge both input and
// fill-in against the budget. Dropping an equation loses deductions only.
#[derive(Default)]
struct SparseParity {
    pivots: BTreeMap<u32, (Vec<u32>, bool)>,
    work: usize,
}

impl SparseParity {
    const MAX_WORK: usize = 1 << 18;

    fn insert(&mut self, mut row: BTreeSet<u32>, mut rhs: bool) -> Option<()> {
        while let Some(j) = row.pop_first() {
            let Some((tail, bit)) = self.pivots.get(&j) else {
                self.pivots.insert(j, (row.into_iter().collect(), rhs));
                return Some(());
            };

            self.work = self.work.saturating_add(tail.len() + 1);

            if self.work > Self::MAX_WORK {
                return Some(());
            }

            rhs ^= bit;

            for &k in tail {
                if !row.remove(&k) {
                    row.insert(k);
                }
            }
        }
        (!rhs).then_some(())
    }

    fn charge(&mut self, size: usize) -> bool {
        self.work = self.work.saturating_add(size);
        self.work <= Self::MAX_WORK
    }
}

pub(super) fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

pub(super) struct Cuts {
    pub rows: Bounds,
    pub objective_step: Option<i64>,
    // A short, sorted list only for columns whose interior has holes.
    domains: Vec<(usize, Vec<f64>)>,
}

impl Cuts {
    pub fn derive(
        problem: &Problem,
        integers: &[usize],
        lo: &mut [f64],
        hi: &mut [f64],
        expired: impl Fn() -> bool,
    ) -> Option<Self> {
        let mut discrete = vec![false; lo.len()];

        for &j in integers {
            discrete[j] = true;
        }

        let objective_step = problem
            .objective()
            .iter()
            .zip(discrete.iter())
            .try_fold(0, |d, (&c, &integer)| {
                if c == 0. {
                    Some(d)
                } else if integer && c.fract() == 0. && c.abs() <= (1_u64 << 51) as f64 {
                    Some(gcd(d, c.abs() as i64))
                } else {
                    None
                }
            })
            .filter(|&step| step > 0);

        let mut lower = problem.row_bounds().lower().to_vec();
        let mut upper = problem.row_bounds().upper().to_vec();
        let mut parity = Vec::new();
        let mut sparse = SparseParity::default();
        let mut domains = Vec::new();

        for i in 0..problem.num_rows() {
            if i % 128 == 0 && expired() {
                break;
            }
            let (cols, values) = problem.constraints().row(i);

            if cols.iter().any(|&j| !discrete[j as usize]) {
                continue;
            }

            if values.iter().any(|a| a.fract() != 0.) {
                // If only a_j is fractional and the RHS is integral, a_j*x_j
                // must be integral. Keep even borderline rounded products.
                if lower[i] == upper[i] && lower[i].fract() == 0. && domains.len() < 64 {
                    let mut fractional = cols.iter().zip(values).filter(|(_, a)| a.fract() != 0.);

                    if let Some((&col, &a)) = fractional.next()
                        && fractional.next().is_none()
                    {
                        let j = col as usize;

                        if hi[j] - lo[j] <= 128. && !domains.iter().any(|(k, _)| *k == j) {
                            let allowed: Vec<_> = (lo[j] as i64..=hi[j] as i64)
                                .map(|x| x as f64)
                                .filter(|x| {
                                    let v = a * x;
                                    (v - v.round()).abs() <= 1e-8
                                })
                                .collect();
                            lo[j] = *allowed.first()?;
                            hi[j] = *allowed.last()?;
                            domains.push((j, allowed));
                        }
                    }
                }

                continue;
            }
            const MAX: f64 = (1_u64 << 51) as f64;
            if values.iter().any(|a| a.abs() > MAX) {
                continue;
            }

            let unit = values.iter().fold(0_i64, |d, a| gcd(d, a.abs() as i64));

            if unit == 0 {
                continue;
            }
            // Integer row activities lie in unit * Z. Integer division avoids
            // rounding a quotient across a multiple on negative RHS values.
            if lower[i].abs() <= MAX {
                let rhs = lower[i].ceil() as i64;
                lower[i] = (-(-rhs).div_euclid(unit) * unit) as f64;
            }
            if upper[i].abs() <= MAX {
                upper[i] = ((upper[i].floor() as i64).div_euclid(unit) * unit) as f64;
            }
            if lower[i] > upper[i] {
                return None;
            }

            if lower[i] != upper[i] || lower[i].abs() > MAX {
                continue;
            }

            let dense = lo.len() <= WIDTH && parity.len() < WIDTH;

            if !dense && (cols.len() > WIDTH || !sparse.charge(cols.len() + 1)) {
                continue;
            }

            let mut eq = Equation {
                rhs: (lower[i] as i64 / unit) & 1 != 0,
                ..Equation::default()
            };

            let mut odd = BTreeSet::new();

            for (&col, &a) in cols.iter().zip(values) {
                let j = col as usize;

                if (a as i64 / unit) & 1 != 0 {
                    if lo[j] == hi[j] {
                        eq.rhs ^= lo[j] as i64 & 1 != 0;
                    } else if dense {
                        eq.bits[j / 64] |= 1 << (j % 64);
                    } else {
                        odd.insert(col);
                    }
                }
            }
            if dense {
                parity.push(eq);
            } else {
                sparse.insert(odd, eq.rhs)?;
            }
        }

        if !parity.is_empty() {
            reduce(&mut parity, lo, hi)?;
        }

        Some(Self {
            rows: Bounds::new(lower, upper).ok()?,
            domains,
            objective_step,
        })
    }

    pub fn split(
        &self,
        integers: &[usize],
        x: &[f64],
        lo: &[f64],
        hi: &[f64],
    ) -> Option<(usize, f64, f64)> {
        // Prefer a disjunction that removes a whole interval of forbidden
        // integers. Otherwise use the most fractional coordinate.
        for (j, domain) in &self.domains {
            let v = x[*j];
            let k = domain.partition_point(|&z| z < v);

            if k > 0
                && k < domain.len()
                && v < domain[k]
                && domain[k - 1] >= lo[*j]
                && domain[k] <= hi[*j]
            {
                return Some((*j, domain[k - 1], domain[k]));
            }
        }

        integers
            .iter()
            .copied()
            .filter(|&j| lo[j] < x[j] && x[j] < hi[j] && x[j].fract() != 0.)
            .max_by(|&j, &k| {
                (x[j] - x[j].round())
                    .abs()
                    .total_cmp(&(x[k] - x[k].round()).abs())
            })
            .map(|j| (j, x[j].floor(), x[j].ceil()))
    }
}
