//! Lift binary demands against two sizes of capacity. Given
//! sum(w_j x_j) <= b + z + m y and 0 <= z <= h, derive lower
//! bounds on p y + q z. Only y needs to be integral on this side.

use super::{Cut, Problem, small};

// Each input weight and bound has absolute value at most 2^20.
// A marginal costs at most the weight plus two lot prices (<= 128).
// Even 96 squared coefficients fit in i64 and all cut terms are
// exactly representable in binary64.
const WIDTH: usize = 64;
const ITEMS: usize = 96;
const INF: i64 = i64::MAX / 2;

#[derive(Clone, Copy, Default)]
struct Item {
    index: usize,
    weight: i64,
    chosen: bool,
    fraction: f64,
}

struct Row<'a> {
    columns: &'a [u32],
    inputs: &'a [Item],
    start: i64,
    large: usize,
    unit: usize,
    modulus: i64,
    cap: i64,
}

struct Line {
    coeff: [i64; ITEMS + 2],
    rhs: i64,
    score: f64,
}

impl Line {
    fn cut(&self, columns: &[u32]) -> Cut {
        let mut ids = Vec::with_capacity(columns.len());
        let mut weights = Vec::with_capacity(columns.len());

        for (&j, &v) in columns.iter().zip(&self.coeff) {
            if v != 0 {
                ids.push(j);
                weights.push(v as f64);
            }
        }
        ((ids, weights), self.rhs as f64)
    }
}

impl<'a> Row<'a> {
    fn read(
        p: &'a Problem,
        ids: &[bool],
        x: &[f64],
        i: usize,
        sign: f64,
        bound: f64,
        scratch: &'a mut [Item; ITEMS],
    ) -> Option<Self> {
        let (cols, vals) = p.constraints().row(i);

        if !(3..=ITEMS + 2).contains(&cols.len()) || !small(bound) {
            return None;
        }

        let mut supplies = vals.iter().enumerate().filter(|(_, v)| sign * **v < 0.);
        // A reversed binary demand has a negative coefficient too.
        // When signs alone are ambiguous, distinguish the two supplies
        // by their domains. The lifting pass accepts signed weights.
        let mut bulk = supplies.clone().filter(|(k, _)| {
            let j = cols[*k] as usize;
            !ids[j] || p.var_bounds().lower()[j] < 0. || p.var_bounds().upper()[j] > 1.
        });
        let ((a, &u), (b, &v)) = match (supplies.next()?, supplies.next()?, supplies.next()) {
            (first, second, None) => (first, second),
            _ => (bulk.next()?, bulk.next()?),
        };

        if !small(u) || !small(v) {
            return None;
        }
        let (unit, large, lo, hi) = if u.abs() < v.abs() {
            (a, b, u.abs() as i64, v.abs() as i64)
        } else {
            (b, a, v.abs() as i64, u.abs() as i64)
        };

        if lo == 0 || !ids[cols[large] as usize] || hi % lo != 0 || (bound as i64) % lo != 0 {
            return None;
        }
        let m = hi / lo;
        let h = p.var_bounds().upper()[cols[unit] as usize];

        if !(2..=WIDTH as i64).contains(&m)
            || p.var_bounds().lower()[cols[unit] as usize] < 0.
            || h >= m as f64
        {
            return None;
        }
        let inputs = &mut scratch[..cols.len() - 2];
        let mut next = inputs.iter_mut();
        let mut start = -(bound as i64) / lo;

        for (j, &v) in vals.iter().enumerate() {
            if j == large || j == unit {
                continue;
            }
            let k = cols[j] as usize;

            if !ids[k]
                || p.var_bounds().lower()[k] < 0.
                || p.var_bounds().upper()[k] > 1.
                || !small(v)
                || (v as i64) % lo != 0
            {
                return None;
            }

            let weight = (sign * v) as i64 / lo;
            let chosen = x[k] > 0.5 || (x[k] == 0.5 && weight < 0);

            if chosen {
                start += weight;
            }

            *next.next()? = Item {
                index: j,
                weight,
                chosen,
                fraction: x[k].min(1. - x[k]),
            };
        }

        inputs.sort_unstable_by(|a, b| {
            b.fraction
                .total_cmp(&a.fraction)
                .then_with(|| b.weight.abs().cmp(&a.weight.abs()))
        });

        Some(Self {
            columns: cols,
            inputs,
            start,
            large,
            unit,
            modulus: m,
            cap: h.floor() as i64,
        })
    }

    fn lift(&self, price: i64, fee: i64, x: &[f64]) -> Option<Line> {
        // Relax y to an unrestricted integer. At demand t = k m + r
        // the cheapest cost is k price plus the cheaper of buying r
        // units or one more lot, provided r units can be purchased.
        let m = self.modulus;
        let width = m as usize;
        let mut cost = [0; 2 * WIDTH];

        for (i, c) in cost[..width].iter_mut().enumerate() {
            *c = if i as i64 <= self.cap {
                price.min(fee * i as i64)
            } else {
                price
            };
        }

        for i in 0..width {
            cost[i + width] = cost[i] + price;
        }

        let r = self.start.rem_euclid(m) as usize;
        let mut rhs = -(self.start.div_euclid(m) * price + cost[r]);
        let mut slack = [INF; WIDTH];
        slack[r] = 0;
        let mut next = [0; WIDTH];
        let mut coeff = [0; ITEMS + 2];
        coeff[self.large] = -price;
        coeff[self.unit] = -fee;
        let mut violation = -(rhs as f64)
            - (price as f64) * x[self.columns[self.large] as usize]
            - (fee as f64) * x[self.columns[self.unit] as usize];

        let mut squared = price * price + fee * fee;

        // At fixed residue all subsets see the same marginal cost.
        // Store the least slack at each residue. The largest valid
        // coefficient for the next flip is the minimum new slack.
        for item in self.inputs {
            if item.fraction < 1e-10 && violation <= 1e-6 {
                return None;
            }

            let change = if item.chosen {
                -item.weight
            } else {
                item.weight
            };

            let offset = change.rem_euclid(m) as usize;
            let mut add = INF;

            for k in 0..width {
                next[k] = slack[k] + cost[k + offset] - cost[k];
                add = add.min(next[k]);
            }

            let (low, high) = slack[..width].split_at_mut(offset);

            for (slot, &value) in high.iter_mut().chain(low).zip(&next) {
                *slot = (*slot).min(value - add);
            }

            let slope = change.div_euclid(m) * price + add;
            coeff[item.index] = if item.chosen {
                rhs -= slope;
                -slope
            } else {
                slope
            };

            violation += slope as f64 * item.fraction;
            squared += slope * slope;
        }

        (violation > 1e-6).then_some(Line {
            coeff,
            rhs,
            score: violation / (squared as f64).sqrt(),
        })
    }
}

pub(super) fn candidates(
    p: &Problem,
    ids: &[bool],
    x: &[f64],
    rows: usize,
    stop: &impl Fn() -> bool,
) -> Vec<Cut> {
    let mut out = Vec::new();
    let b = p.row_bounds();
    let mut work = 0;
    let mut scratch = [Item::default(); ITEMS];

    for i in 0..rows {
        if i % 128 == 0 && stop() {
            break;
        }

        for (sign, bound) in [(1., b.upper()[i]), (-1., -b.lower()[i])] {
            let Some(r) = Row::read(p, ids, x, i, sign, bound, &mut scratch) else {
                continue;
            };
            let y = x[r.columns[r.large] as usize];

            if (y.round() - y).abs() < 1e-7 && r.inputs[0].fraction < 1e-7 {
                continue;
            }
            // Project the unit purchases away, then retain only the
            // most violated joint bound per unit of normal length.
            if let Some(line) = r.lift(1, 0, x) {
                out.push(line.cut(r.columns));
            }

            if let Some(line) = (1..=r.modulus)
                .filter_map(|k| r.lift(k, 1, x))
                .max_by(|a, b| a.score.total_cmp(&b.score))
            {
                out.push(line.cut(r.columns));
            }
            work += r.modulus * r.modulus * r.inputs.len() as i64;

            if stop() || work > 1_000_000 || out.len() > 512 {
                return out;
            }
        }
    }

    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn model(weights: &[i64], m: i64, cap: f64, b: i64, factor: f64) -> Problem {
        let n = weights.len() + 2;
        let entries = [-1, -m]
            .into_iter()
            .chain(weights.iter().copied())
            .enumerate()
            .map(|(j, w)| (0, j, w as f64 * factor));

        let mut upper = vec![1.; n];
        upper[0] = cap;
        upper[1] = 100.;

        let mut lower = vec![0.; n];
        lower[1] = -100.;
        let rhs = b as f64 * factor;
        let bounds = if factor > 0. {
            Bounds::new(vec![f64::NEG_INFINITY], vec![rhs])
        } else {
            Bounds::new(vec![rhs], vec![f64::INFINITY])
        };

        Problem::minimize(
            vec![0.; n],
            Csr::from_triplets(1, n, entries).unwrap(),
            bounds.unwrap(),
            Bounds::new(lower, upper).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn valid_on_every_binary_slice_and_both_sides_of_each_lot_boundary() {
        let mut checked = 0;

        for seed in 0..192_i64 {
            let m = 2 + seed % 17;
            let cap = ((seed * 11) % m) as f64 + 0.25;
            let b = seed % 19 - 8;
            let weights: Vec<_> = (0..6)
                .map(|k| {
                    let weight = 1 + (seed * 13 + k * 7) % (2 * m + 1);

                    if seed >= 96 && seed >> k & 1 != 0 {
                        -weight
                    } else {
                        weight
                    }
                })
                .collect();

            let factor = if seed % 2 == 0 { 3. } else { -5. };
            let p = model(&weights, m, cap, b, factor);
            let mut ids = vec![true; 8];
            ids[0] = false;
            let mut x = [0.; 8];

            for (j, v) in x[2..].iter_mut().enumerate() {
                *v = ((j as i64 * 11 + seed) % 17) as f64 / 16.;
            }

            x[1] = (weights
                .iter()
                .zip(&x[2..])
                .map(|(&w, &v)| w as f64 * v)
                .sum::<f64>()
                - b as f64)
                / m as f64;

            for ((cols, coefficients), rhs) in candidates(&p, &ids, &x, 1, &|| false) {
                checked += 1;
                let lhs = |v: &[f64]| {
                    cols.iter()
                        .zip(&coefficients)
                        .map(|(&j, &a)| a * v[j as usize])
                        .sum::<f64>()
                };
                assert!(lhs(&x) > rhs + 1e-7);
                assert!(cols.is_sorted());

                for bits in 0..64 {
                    let mut y = [0.; 8];
                    let mut total = -b;

                    for (k, &w) in weights.iter().enumerate() {
                        let z = (bits >> k) & 1;
                        y[k + 2] = z as f64;
                        total += z * w;
                    }
                    // More lots or a larger unit purchase can only
                    // lower the activity of a cut.
                    let q = total.div_euclid(m);

                    for lots in q..=q + 1 {
                        y[1] = lots as f64;
                        y[0] = (total - lots * m).max(0) as f64;

                        if y[0] <= cap {
                            assert!(lhs(&y) <= rhs, "{seed} {bits} {lots}");
                        }
                    }
                }
            }

            ids[1] = false;
            assert!(candidates(&p, &ids, &x, 1, &|| false).is_empty());
        }
        assert!(checked > 20);
    }

    #[test]
    fn complements_lift_the_same_lot_inequality_at_the_halfway_point() {
        let ids = [false, true, true];
        let x = [0., 13. / 16., 0.5];

        for factor in [1., -7.] {
            let p = model(&[-13], 8, 4., -13, factor);
            let cuts = candidates(&p, &ids, &x, 1, &|| false);
            assert!(cuts.contains(&((vec![1, 2], vec![-1., -2.]), -2.)));
        }
    }

    #[test]
    fn one_heavy_demand_needs_a_whole_extra_lot() {
        let p = model(&[13], 8, 4., 0, 1.);
        let ids = [false, true, true];
        let x = [0., 13. / 16., 0.5];
        let cuts = candidates(&p, &ids, &x, 1, &|| false);
        assert!(cuts.contains(&((vec![1, 2], vec![-1., 2.]), 0.)));
        assert!(candidates(&p, &ids, &x, 1, &|| true).is_empty());
        assert!(candidates(&p, &[false, true, false], &x, 1, &|| false).is_empty());
    }
}
