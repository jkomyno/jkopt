//! Simultaneous prices for overlapping demands and their implications.

mod exchange;
pub(super) mod quotas;

use super::{Problem, prices::bound};
pub(super) use exchange::improve;

pub(super) fn trial(
    p: &Problem,
    step: Option<f64>,
    advance: &mut impl FnMut() -> bool,
) -> Option<(f64, f64)> {
    let a = p.constraints();
    let vars = p.var_bounds();
    let rows = p.row_bounds();
    let sign = p.sense().sign();

    if p.num_vars() > 100_000 || p.num_rows() > 100_000 || a.nnz() > 500_000 {
        return None;
    }

    let mut cost = Vec::with_capacity(p.num_vars());

    for (j, &c) in p.objective().iter().enumerate() {
        let (l, h) = (vars.lower()[j], vars.upper()[j]);

        if h != 1. || !(l == 1. || (l == 0. && sign * c >= 0.)) {
            return None;
        }
        cost.push(sign * c);
    }

    let mut degree = vec![0.; cost.len()];
    let mut count = degree.clone();

    let mut prices = vec![0.; p.num_rows()];
    let mut links = false;

    for (i, y) in prices.iter_mut().enumerate() {
        let (cols, v) = a.row(i);
        let l = rows.lower()[i];

        if cols.is_empty() || rows.upper()[i].is_finite() {
            return None;
        }

        if l > 0. && v.iter().all(|&x| x == 1.) {
            *y = 1.;

            for &j in cols {
                count[j as usize] += 1.;
            }
        } else if l == 0. && v.len() == 2 && v[0].abs() == 1. && v[0] == -v[1] {
            links = true;
        } else {
            return None;
        }

        for &j in cols {
            degree[j as usize] += 1.;
        }
    }

    if !links || !count.iter().any(|&d| d > 1.) {
        return None;
    }

    // Start with equal prices. No free column pays more than its cost.
    let unit = count
        .iter()
        .enumerate()
        .filter(|&(j, &d)| d > 0. && vars.lower()[j] == 0.)
        .map(|(j, &d)| cost[j] / d)
        .reduce(f64::min)?;

    if !(1e-6..=1e6).contains(&unit) || !advance() {
        return None;
    }

    for y in &mut prices {
        *y *= unit;
    }
    let mut best = bound(p, vars, &prices, step)?;
    let mut y = prices.clone();
    let mut x = cost.clone();
    // Cauchy-Schwarz bounds the squared change in each reduced cost
    // by its column degree times the sum of squared price changes.
    let scale = (0..p.num_rows())
        .map(|i| 1. / a.row(i).0.iter().map(|&j| degree[j as usize]).sum::<f64>())
        .collect::<Vec<_>>();

    for t in 0..512 {
        if !advance() {
            break;
        }

        let mu = unit / (1. + t as f64 / 64.).powi(4);

        x.copy_from_slice(&cost);

        for (i, &price) in y.iter().enumerate() {
            let (cols, v) = a.row(i);

            for (&j, &coef) in cols.iter().zip(v) {
                x[j as usize] -= price * coef;
            }
        }

        // Minimize reduced cost plus mu/2 times squared distance to
        // the box center. Only unsmoothed, independently checked prices
        // can improve the returned bound.
        for (v, &l) in x.iter_mut().zip(vars.lower()) {
            *v = (0.5 - *v / mu).clamp(l, 1.);
        }

        let momentum = t as f64 / (t + 3) as f64;

        for (i, (v, q)) in y.iter_mut().zip(&mut prices).enumerate() {
            let residual = rows.lower()[i] - a.row_dot(i, &x);
            let next = (*v + mu * scale[i] * residual).max(0.);
            *v = next + momentum * (next - *q);
            *q = next;
        }

        if t % 128 == 127
            && let Some(b) = bound(p, vars, &prices, step)
        {
            best = best.max(b);
        }
    }

    Some((best, unit))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn prices_pay_for_prerequisites_without_double_counting() {
        // Buying either cheap item forces a third purchase. Buying
        // the shared item directly covers both demands at cost three.
        let p = Problem::minimize(
            vec![1., 1., 3., 2., -1.],
            Csr::from_triplets(
                4,
                5,
                [
                    (0, 0, 1.),
                    (0, 2, 1.),
                    (1, 1, 1.),
                    (1, 2, 1.),
                    (2, 3, 1.),
                    (2, 0, -1.),
                    (3, 3, 1.),
                    (3, 1, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![1., 1., 0., 0.], vec![f64::INFINITY; 4]).unwrap(),
            Bounds::new(vec![0., 0., 0., 0., 1.], vec![1.; 5]).unwrap(),
        )
        .unwrap();

        let ids = [0, 1, 2, 3, 4];
        let seed = super::super::candidate(&p, vec![1., 1., 0., 1., 1.], &ids, 0.).unwrap();
        assert!(improve(&p, &ids, &seed, 1., 2., || true).is_none());
        let improved = improve(&p, &ids, &seed, 1., 2., || false).unwrap();
        assert_eq!(improved.x, [0., 0., 1., 0., 1.]);
        assert_eq!(improved.objective, 2.);
        assert_eq!(improved.violation, 0.);
        assert!(trial(&p, Some(1.), &mut || false).is_none());
        let mut first = true;
        assert_eq!(
            trial(&p, Some(1.), &mut || std::mem::take(&mut first)),
            Some((1., 1.))
        );
        assert_eq!(trial(&p, Some(1.), &mut || true), Some((2., 1.)));
    }

    #[test]
    fn compare_shared_demands_with_every_binary_assignment() {
        let mut seed = 71u32;
        let mut next = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            seed >> 16
        };

        for _ in 0..128 {
            let mut entries = vec![(4, 5, 1.), (4, 1, -1.), (5, 5, 1.), (5, 2, -1.)];
            let mut rhs = vec![0.; 6];

            for (i, b) in rhs.iter_mut().enumerate().take(4) {
                entries.push((i, 0, 1.));
                *b = 1.;

                for j in 1..6 {
                    if !next().is_multiple_of(3) {
                        entries.push((i, j, 1.));

                        if next().is_multiple_of(4) {
                            *b += 1.;
                        }
                    }
                }
            }

            let p = Problem::minimize(
                (0..6).map(|_| 1. + (next() % 5) as f64).collect(),
                Csr::from_triplets(6, 6, entries).unwrap(),
                Bounds::new(rhs, vec![f64::INFINITY; 6]).unwrap(),
                Bounds::new(vec![0.; 6], vec![1.; 6]).unwrap(),
            )
            .unwrap();
            let (lower, _) = trial(&p, Some(1.), &mut || true).unwrap();

            for mask in 0..64 {
                let x = std::array::from_fn::<_, 6, _>(|j| ((mask >> j) & 1) as f64);

                if (0..6).all(|i| p.constraints().row_dot(i, &x) >= p.row_bounds().lower()[i]) {
                    assert!(lower <= p.objective_value(&x));
                }
            }
        }
    }
}
