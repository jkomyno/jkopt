//! Dual ascent for unit demands with a quadratic penalty on purchases.
//! Backtracking estimates curvature using only the sets near break-even.

use super::{Problem, Walk};

impl Walk {
    // Clip each purchase to one. This preserves unit demands and can
    // only decrease nonnegative costs. Price each demand, subtracting
    // the full discount of every set cheaper than its rows. At most
    // 1e6 incidences each contribute at most 10000 * 2^24 in magnitude.
    fn certify(&self, prices: &[f64]) -> i64 {
        const SCALE: i64 = 1 << 24;
        let units = prices
            .iter()
            .map(|&y| (y.clamp(0., 10000.) * SCALE as f64).round() as i64)
            .collect::<Vec<_>>();
        let mut lower = units.iter().sum::<i64>();

        for (set, &cost) in self.sets.iter().zip(&self.cost) {
            let value = set.iter().map(|&i| units[i]).sum::<i64>();
            lower -= (value - cost * SCALE).max(0);
        }

        -(-lower).div_euclid(SCALE)
    }

    pub(super) fn price(
        &self,
        p: &Problem,
        ids: &[usize],
        advance: &mut impl FnMut() -> bool,
    ) -> Option<(f64, Vec<f64>)> {
        let sign = p.sense().sign();
        let offset = sign * p.offset();

        if offset.fract() != 0.
            || offset.abs() > (1_u64 << 51) as f64
            || p.objective().iter().any(|&c| sign * c < 0.)
        {
            return None;
        }
        let mut integer = vec![false; p.num_vars()];

        for &j in ids {
            integer[j] = true;
        }

        if self
            .sets
            .iter()
            .zip(integer)
            .any(|(s, b)| !b && !s.is_empty())
        {
            return None;
        }

        let unit = self.unit();

        let mut y = vec![0.; self.rows.len()];
        let mut previous = y.clone();
        let mut next = y.clone();
        let mut g = y.clone();
        let mut curvature = 1.;
        let mut best = 0.;
        let mut witness = y.clone();

        let rounds = (8 * self.rows.len()).min(1600);

        'outer: for t in 0..rounds {
            if !advance() {
                break;
            }

            let mu = 0.8 * unit / (1. + t as f64 / 150.).powi(3);
            let mut penalty = 0.;

            g.fill(1.);

            for (set, &cost) in self.sets.iter().zip(&self.cost) {
                let v = set.iter().fold(-(cost as f64), |s, &i| s + y[i]);

                if v > 0. {
                    let x = (v / mu).min(1.);
                    penalty += (v - 0.5 * mu * x) * x;

                    for &i in set {
                        g[i] -= x;
                    }
                }
            }

            // Accept a step if the local quadratic majorizes the
            // smoothed discounts. Only the exact check uses the prices.
            loop {
                let mut limit = penalty;

                for i in 0..y.len() {
                    next[i] = (y[i] + g[i] * mu / curvature).max(0.);
                    let d = next[i] - y[i];
                    limit += d * (1. - g[i] + 0.5 * d * curvature / mu);
                }
                let mut raw = next.iter().sum::<f64>();
                let mut trial = 0.;

                for (set, &cost) in self.sets.iter().zip(&self.cost) {
                    let v = set.iter().fold(-(cost as f64), |s, &i| s + next[i]);

                    if v > 0. {
                        raw -= v;
                        let x = (v / mu).min(1.);
                        trial += (v - 0.5 * mu * x) * x;
                    }
                }

                if raw > best {
                    best = raw;
                    witness.copy_from_slice(&next);
                }

                if trial <= limit + 1e-12 {
                    break;
                }

                curvature *= 2.;

                if curvature > 1e9 || !advance() {
                    break 'outer;
                }
            }

            let momentum = t as f64 / (t + 3) as f64;

            for i in 0..y.len() {
                y[i] = next[i] + momentum * (next[i] - previous[i]);
            }

            std::mem::swap(&mut previous, &mut next);
            curvature *= 0.94;
        }

        Some((offset + self.certify(&witness) as f64, witness))
    }
}

#[cfg(test)]
mod tests {
    use super::super::PRICED_ROWS_PER_SET;
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn integral_cover_bound_requires_integer_purchases() {
        // The triangle has a fractional cover of cost 1.5.
        let p = Problem::minimize(
            vec![1.; 3],
            Csr::from_triplets(
                3,
                3,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (1, 1, 1.),
                    (1, 2, 1.),
                    (2, 0, 1.),
                    (2, 2, 1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![1.; 3], vec![f64::INFINITY; 3]).unwrap(),
            Bounds::new(vec![0.; 3], vec![2.; 3]).unwrap(),
        )
        .unwrap()
        .with_offset(-3.)
        .unwrap();
        let cover = Walk::read(&p, PRICED_ROWS_PER_SET).unwrap();
        assert_eq!(
            cover.price(&p, &[0, 1, 2], &mut || true).map(|v| v.0),
            Some(-1.)
        );
        assert_eq!(cover.price(&p, &[0, 1], &mut || true), None);
        assert_eq!(
            cover.price(&p, &[0, 1, 2], &mut || false).map(|v| v.0),
            Some(-3.)
        );
    }

    #[test]
    fn overlapping_demands_never_overprice_an_enumerated_cover() {
        let mut state = 9_u64;
        let mut rand = |n| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as usize % n
        };

        for _ in 0..128 {
            let costs = (0..7).map(|_| (1 + rand(9)) as f64).collect::<Vec<_>>();
            let mut rows = [0; 5];
            let mut entries = Vec::new();

            for (i, r) in rows.iter_mut().enumerate() {
                *r = 1 + rand(127);

                if i < 2 {
                    *r |= 1;
                }
                for j in 0..7 {
                    if *r & (1 << j) != 0 {
                        entries.push((i, j, 1.));
                    }
                }
            }

            let optimum = (0..128)
                .filter(|&bits| rows.iter().all(|&r| r & bits != 0))
                .map(|bits| {
                    costs
                        .iter()
                        .enumerate()
                        .filter(|&(j, _)| bits & (1 << j) != 0)
                        .map(|(_, c)| c)
                        .sum::<f64>()
                })
                .reduce(f64::min)
                .unwrap();

            let p = Problem::minimize(
                costs,
                Csr::from_triplets(5, 7, entries).unwrap(),
                Bounds::new(vec![1.; 5], vec![f64::INFINITY; 5]).unwrap(),
                Bounds::new(vec![0.; 7], vec![1.; 7]).unwrap(),
            )
            .unwrap();
            let cover = Walk::read(&p, PRICED_ROWS_PER_SET).unwrap();
            let ids = [0, 1, 2, 3, 4, 5, 6];
            let mut remaining = 64;
            let (b, prices) = cover
                .price(&p, &ids, &mut || {
                    remaining -= 1;
                    remaining >= 0
                })
                .unwrap();
            assert!(b <= optimum);
            let mut restricted = Walk::read(&p, PRICED_ROWS_PER_SET).unwrap();
            restricted.restrict(&prices);
            assert!(restricted.rows.iter().all(|row| !row.is_empty()));
            assert_eq!(restricted.certify(&prices), cover.certify(&prices));
            let adversarial = rows.map(|_| rand(20) as f64 + 0.1);
            assert!(cover.certify(&adversarial) as f64 <= optimum);
        }
    }
}
