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

// In a primitive equality, reduce modulo the gcd of every coefficient
// except a_j. Then a_j is invertible, so x_j has one possible residue.
// Coefficients and rhs are bounded by 2^51. Use i128 for Bezout products.
fn residues(
    cols: &[u32],
    values: &[f64],
    unit: i64,
    rhs: i64,
    lo: &mut [f64],
    hi: &mut [f64],
    domains: &mut Vec<(usize, Vec<f64>)>,
) -> Option<()> {
    let mut prefix = Vec::with_capacity(values.len());
    let mut divisor = 0;

    for &a in values {
        prefix.push(divisor);
        divisor = gcd(divisor, a.abs() as i64);
    }

    let mut suffix = 0;

    for k in (0..cols.len()).rev() {
        let j = cols[k] as usize;
        let a = values[k] as i64;
        let modulus = gcd(prefix[k], suffix) / unit;
        suffix = gcd(suffix, a.abs());

        if modulus < 2 || !lo[j].is_finite() || !hi[j].is_finite() {
            continue;
        }

        let m = i128::from(modulus);
        let (mut r, mut s) = (m, i128::from(a / unit).rem_euclid(m));
        let (mut u, mut v) = (0, 1);

        while s != 0 {
            (u, v) = (v, u - (r / s) * v);
            (r, s) = (s, r % s);
        }
        debug_assert_eq!(r, 1);
        let residue = (u * i128::from(rhs / unit)).rem_euclid(m);
        let (l, h) = (lo[j] as i128, hi[j] as i128);
        let first = l + (residue - l).rem_euclid(m);
        let last = h - (h - residue).rem_euclid(m);

        if first > last {
            return None;
        }
        lo[j] = first as f64;
        hi[j] = last as f64;

        if first != last
            && (last - first) / m <= 128
            && domains.len() < 64
            && !domains.iter().any(|&(col, _)| col == j)
        {
            let allowed = (0..=(last - first) / m)
                .map(|t| (first + t * m) as f64)
                .collect();
            domains.push((j, allowed));
        }
    }
    Some(())
}

// The other terms sum to a multiple of d. Subtract the most favorable
// contribution of a bounded variable, round the remainder to that
// multiple, then restore its least favorable contribution.
fn tighten_remainder(
    cols: &[u32],
    a: &[f64],
    lo: &[f64],
    hi: &[f64],
    lower: &mut f64,
    upper: &mut f64,
) {
    let Some(k) = (0..a.len()).min_by_key(|&i| a[i].abs() as i64) else {
        return;
    };
    let j = cols[k] as usize;

    if !lo[j].is_finite() || !hi[j].is_finite() {
        return;
    }

    let d = a[..k]
        .iter()
        .chain(&a[k + 1..])
        .fold(0, |g, v| gcd(g, v.abs() as i64));

    let (l, h) = (lo[j] as i128, hi[j] as i128);
    let v = a[k] as i128;
    let d = i128::from(d);

    if d == 0 || v.abs() * (h - l) >= d {
        return;
    }

    let round = |u: f64, v: i128| {
        if u.abs() > (1_u64 << 51) as f64 {
            return u;
        }
        let rhs = u.floor() as i128;
        let (min, max) = if v > 0 {
            (v * l, v * h)
        } else {
            (v * h, v * l)
        };

        // The intermediates fit in 106 bits. Since max - min < d,
        // the final value is within d of rhs and fits exactly in f64.
        let bound = (rhs - min).div_euclid(d) * d + max;
        u.min(bound as f64)
    };
    *lower = -round(-*lower, -v);
    *upper = round(*upper, v);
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

            if values.len() >= 2 && values.iter().any(|a| a.abs() > unit as f64) {
                tighten_remainder(cols, values, lo, hi, &mut lower[i], &mut upper[i]);
            }

            if lower[i] > upper[i] {
                return None;
            }

            if lower[i] != upper[i] || lower[i].abs() > MAX {
                continue;
            }

            if (2..=WIDTH).contains(&cols.len()) && values.iter().any(|a| a.abs() > unit as f64) {
                residues(cols, values, unit, lower[i] as i64, lo, hi, &mut domains)?;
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bounded_remainders_preserve_signed_integer_slices() {
        for v in [-3., -1., 1., 3.] {
            for left in -3..=2 {
                for right in left..=3 {
                    for side in -20..=20 {
                        let mut l = side as f64;
                        let mut h = l + 5.;
                        let a = [-14., v, 21.];
                        let lo = [-2., left as f64, -2.];
                        let hi = [2., right as f64, 2.];
                        tighten_remainder(&[0, 1, 2], &a, &lo, &hi, &mut l, &mut h);
                        assert!(l >= side as f64 && h <= side as f64 + 5.);

                        for k in -5..=5 {
                            for x in left..=right {
                                let value = (7 * k) as f64 + v * x as f64;
                                assert_eq!(
                                    (side as f64..=side as f64 + 5.).contains(&value),
                                    (l..=h).contains(&value)
                                );
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn small_switch_cannot_bridge_the_next_multiple() {
        let (mut l, mut h) = (4200., 8500.);
        tighten_remainder(
            &[0, 1, 2],
            &[4000., 4000., 1.],
            &[0.; 3],
            &[4., 4., 1.],
            &mut l,
            &mut h,
        );
        assert_eq!((l, h), (8000., 8001.));
    }

    #[test]
    fn signed_residues_match_direct_divisibility() {
        for (a, b, scale) in [
            (2, 3, 1),
            (-4, 9, 7),
            (7, -15, 3),
            (-11, -6, 5),
            ((1_i64 << 51) - 3, (1_i64 << 51) - 1, 1),
        ] {
            for rhs in -20..=20 {
                for base in [-(1_i64 << 53), -17, (1_i64 << 53) - 33] {
                    let allowed = (base..=base + 33)
                        .filter(|&x| {
                            (i128::from(a) * i128::from(x) - i128::from(rhs)) % i128::from(b) == 0
                        })
                        .map(|x| x as f64)
                        .collect::<Vec<_>>();

                    let mut lo = [base as f64, f64::NEG_INFINITY];
                    let mut hi = [(base + 33) as f64, f64::INFINITY];
                    let mut domains = Vec::new();
                    let ok = residues(
                        &[0, 1],
                        &[(a * scale) as f64, (b * scale) as f64],
                        scale,
                        rhs * scale,
                        &mut lo,
                        &mut hi,
                        &mut domains,
                    );

                    assert_eq!(ok.is_some(), !allowed.is_empty());

                    if !allowed.is_empty() {
                        assert_eq!(lo[0], allowed[0]);
                        assert_eq!(hi[0], *allowed.last().unwrap());
                    }

                    if allowed.len() > 1 {
                        assert_eq!(domains[0].1, allowed);
                    }
                }
            }
        }
    }
}
