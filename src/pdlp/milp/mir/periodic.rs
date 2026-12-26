//! Integer multiples of the same period vanish from each equation modulo
//! that period. Combining the remaining activities gives new congruences.

use super::super::integral::gcd;
use super::{Cut, Problem, small};

const WIDTH: usize = u32::BITS as usize;
const CANDIDATES: usize = 2048;

struct Equation {
    terms: Vec<(usize, i64)>,
    rhs: i64,
}

impl Equation {
    fn read(p: &Problem, integer: &[bool], i: usize) -> Option<(Self, i64)> {
        let b = p.row_bounds().lower()[i];
        let (js, vs) = p.constraints().row(i);

        if js.len() > WIDTH || !small(b) || b != p.row_bounds().upper()[i] {
            return None;
        }

        let mut terms = Vec::new();
        let mut divisor = 0;

        for (&j, &v) in js.iter().zip(vs) {
            let j = j as usize;

            if integer[j] {
                if !small(v) || v.abs() == 1. {
                    return None;
                }
                divisor = gcd(divisor, v.abs() as i64);
            } else if v.abs() == 1.
                && small(p.var_bounds().lower()[j])
                && small(p.var_bounds().upper()[j])
            {
                terms.push((j, v as i64));
            } else {
                return None;
            }
        }

        (!terms.is_empty() && divisor != 1).then_some((
            Self {
                terms,
                rhs: b as i64,
            },
            divisor,
        ))
    }

    fn coefficient(&self, j: usize) -> i64 {
        self.terms
            .iter()
            .find_map(|&(col, a)| (col == j).then_some(a))
            .unwrap_or(0)
    }

    fn eliminate(
        &mut self,
        pivot: &Self,
        factor: i64,
        period: i64,
        dense: &mut [i64],
        merged: &mut Vec<(usize, i64)>,
    ) -> bool {
        for &(j, a) in &self.terms {
            dense[j] = a;
        }
        for &(j, a) in &pivot.terms {
            dense[j] += factor * a;
        }

        merged.clear();

        for &(j, _) in self.terms.iter().chain(&pivot.terms) {
            let a = std::mem::take(&mut dense[j]);

            if a != 0 {
                merged.push((j, a));
            }
        }

        if merged.len() > WIDTH || merged.iter().any(|&(_, a)| a.abs() > 2) {
            return false;
        }

        merged.sort_unstable_by_key(|&(j, _)| j);
        std::mem::swap(&mut self.terms, merged);
        self.rhs = (self.rhs + factor * pivot.rhs).rem_euclid(period);
        true
    }

    fn separate(&self, p: &Problem, x: &[f64], period: i64, cuts: &mut Vec<Cut>) {
        let d = period as f64;
        let residual = self
            .terms
            .iter()
            .fold(self.rhs as f64, |b, &(j, a)| b - x[j] * a as f64)
            .rem_euclid(d);

        if self.terms.is_empty() || residual.min(d - residual) < 1e-6 {
            return;
        }

        let vars = p.var_bounds();

        // The fractional count and the current position only choose
        // endpoints. Every choice yields a valid cut.
        let thresholds = [0.5, 0., 1., 1. - residual / d];
        let mut seen = [0u32; 4];

        for (index, threshold) in thresholds.into_iter().enumerate() {
            let mut upper = 0u32;
            let mut rhs = self.rhs;

            for (k, &(j, a)) in self.terms.iter().enumerate() {
                let (lo, hi) = (vars.lower()[j], vars.upper()[j]);
                let distance = if a > 0 { x[j] - lo } else { hi - x[j] };

                if (distance <= threshold * (hi - lo)) == (a > 0) {
                    rhs -= a * lo as i64;
                } else {
                    upper |= 1 << k;
                    rhs -= a * hi as i64;
                }
            }

            seen[index] = upper;

            if seen[..index].contains(&upper) {
                continue;
            }

            let r = rhs.rem_euclid(period);

            if r == 0 {
                continue;
            }

            // In nonnegative distances from the selected endpoints,
            // P - N is congruent to r. Either P >= r or N >= d - r.
            // Thus (d-r)P + rN >= r(d-r). At most 32 coefficients of
            // size two and endpoints and period <= 2^20 keep the
            // translated cut below 2^47, exact in binary64.
            let mut limit = -r * (period - r);
            let mut activity = 0.;
            let coefficient = |k: usize, a: i64| {
                let forward = (upper & (1 << k) == 0) == (a > 0);

                if forward { a * (r - period) } else { a * r }
            };

            for (k, &(j, a)) in self.terms.iter().enumerate() {
                let c = coefficient(k, a);
                let base = if upper & (1 << k) == 0 {
                    vars.lower()[j]
                } else {
                    vars.upper()[j]
                };
                limit += c * base as i64;
                activity += c as f64 * x[j];
            }

            if activity - limit as f64 > 1e-6 * d {
                let row = self
                    .terms
                    .iter()
                    .enumerate()
                    .map(|(k, &(j, a))| (j as u32, coefficient(k, a) as f64))
                    .unzip();
                cuts.push((row, limit as f64));

                if cuts.len() == CANDIDATES {
                    break;
                }
            }
        }
    }
}

pub(super) fn candidates(
    p: &Problem,
    integer: &[bool],
    x: &[f64],
    rows: usize,
    stop: &impl Fn() -> bool,
) -> Vec<Cut> {
    let mut cuts = Vec::new();

    if !integer.contains(&false) {
        return cuts;
    }

    let mut equations = Vec::new();
    let mut period = 0;

    for i in 0..rows {
        if let Some((eq, divisor)) = Equation::read(p, integer, i) {
            // Fixed counts can disappear in presolve. The resulting
            // equation holds exactly and contributes divisor zero.
            period = gcd(period, divisor);

            if period == 1 {
                return cuts;
            }

            equations.push(eq);
        }
    }

    if period == 0 {
        return cuts;
    }

    let mut columns = Vec::new();

    for eq in &equations {
        if stop() || cuts.len() >= CANDIDATES {
            return cuts;
        }

        columns.extend(eq.terms.iter().map(|&(j, _)| j));
        eq.separate(p, x, period, &mut cuts);
    }

    columns.sort_unstable();
    columns.dedup();

    // Activities far from both endpoints weaken a residue inequality.
    // Eliminate them first, preferring short rows to limit fill.
    let vars = p.var_bounds();
    let distance = |j: usize| (x[j] - vars.lower()[j]).min(vars.upper()[j] - x[j]);
    columns.sort_by(|&j, &k| {
        distance(k)
            .total_cmp(&distance(j))
            .then_with(|| p.objective()[j].abs().total_cmp(&p.objective()[k].abs()))
    });

    let mut dense = vec![0; p.num_vars()];
    let mut merged = Vec::new();
    let mut done = 0;
    let mut budget = 250_000usize;

    for j in columns {
        if stop() || done == equations.len() || budget < equations.len() {
            break;
        }
        budget -= equations.len();
        let k = equations
            .iter()
            .enumerate()
            .skip(done)
            .filter(|(_, eq)| eq.coefficient(j).abs() == 1)
            .min_by_key(|(_, eq)| eq.terms.len())
            .map(|(i, _)| i);
        let Some(k) = k else { continue };
        equations.swap(done, k);
        let (prefix, rest) = equations.split_at_mut(done);
        let Some((pivot, tail)) = rest.split_first_mut() else {
            break;
        };
        let direction = -pivot.coefficient(j);
        done += 1;

        for eq in prefix.iter_mut().chain(tail) {
            if cuts.len() >= CANDIDATES {
                return cuts;
            }

            let factor = direction * eq.coefficient(j);

            if factor != 0 && eq.eliminate(pivot, factor, period, &mut dense, &mut merged) {
                eq.separate(p, x, period, &mut cuts);
            }
        }
    }

    cuts
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn a_fractional_equation_cannot_be_rounded_into_a_congruence() {
        for (rhs, period) in [(-1. - 1e-12, 6.), (-1., 6. - 1e-12)] {
            let p = Problem::minimize(
                vec![1., 0.],
                Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, -period)]).unwrap(),
                Bounds::equal_to(vec![rhs]).unwrap(),
                Bounds::new(vec![0.; 2], vec![6., 1.]).unwrap(),
            )
            .unwrap();

            assert!(candidates(&p, &[false, true], &[0., -rhs / period], 1, &|| false).is_empty());
        }
    }

    #[test]
    fn residue_cuts_hold_on_translated_and_reflected_grids() {
        let integer = [false, false, false, true, true];

        for period in 2..=7 {
            let d = f64::from(period);

            for sign in [-1., 1.] {
                let p = Problem::minimize(
                    vec![0., 1., 1., 0., 0.],
                    Csr::from_triplets(
                        2,
                        5,
                        [
                            (0, 0, 1.),
                            (0, 1, -1.),
                            (0, 3, -d),
                            (1, 0, sign),
                            (1, 2, 1.),
                            (1, 4, d),
                        ],
                    )
                    .unwrap(),
                    Bounds::equal_to(vec![-1., 2.]).unwrap(),
                    Bounds::new(
                        vec![-d, -2., -3., -4., -4.],
                        vec![d, d - 3., d - 4., 4., 4.],
                    )
                    .unwrap(),
                )
                .unwrap();

                let mut count = 0;

                for u in [-2., d - 3.] {
                    for v in [-3., d - 4.] {
                        let x = [0., u, v, 0., 0.];

                        for ((js, vs), limit) in candidates(&p, &integer, &x, 2, &|| false) {
                            count += 1;

                            for y in -2 * period..=2 * period {
                                let y = f64::from(y) / 2.;
                                let first = (y + 1. + 2.).rem_euclid(d) - 2.;
                                let second = (2. - sign * y + 3.).rem_euclid(d) - 3.;

                                if first > d - 3. || second > d - 4. {
                                    continue;
                                }
                                let point = [
                                    y,
                                    first,
                                    second,
                                    (y - first + 1.) / d,
                                    (2. - sign * y - second) / d,
                                ];

                                let val = js
                                    .iter()
                                    .zip(&vs)
                                    .map(|(&j, a)| point[j as usize] * a)
                                    .sum::<f64>();
                                assert!(
                                    val <= limit,
                                    "period {d}, point {point:?}, cut {val} <= {limit}"
                                );
                            }
                        }
                    }
                }
                assert!(count > 0);
            }
        }
    }
}
