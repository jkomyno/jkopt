//! Minimize cᵀx + offset + yᵀ(z - Ax) over the variable and row boxes.
//! A separating ray uses zero costs and offset.

use core::cmp::Ordering;

use super::{Bounds, Problem};
use crate::pdlp::rounding::FilteredDot;
use crate::scalar::products::{product_sum_sign, rounded_dot};

impl FilteredDot {
    // Return the size of the term for the separation test. Only a
    // definite nonzero price can rule out a finite endpoint.
    #[inline]
    fn price(&mut self, bounds: &Bounds, i: usize, rate: Self, factor: f64) -> Option<f64> {
        let v = rate.dot.value();

        if v == 0. && rate.remainders == 0. {
            return Some(0.);
        }
        if !v.is_finite() || !rate.remainders.is_finite() {
            self.remainders = f64::INFINITY;
            return Some(0.);
        }

        let x = if v > 0. {
            bounds.lower()[i]
        } else {
            bounds.upper()[i]
        };

        let mut scale = x.abs();

        if v.abs() <= factor * rate.remainders {
            // Near a sign change either endpoint can minimize the form.
            scale = bounds.lower()[i].abs().max(bounds.upper()[i].abs());

            if !scale.is_finite() {
                self.remainders = f64::INFINITY;
                return Some(0.);
            }
        }

        if !x.is_finite() {
            return None;
        }

        self.remainders = rate.remainders.mul_add(scale, self.remainders);

        if v == 0. || x == 0. {
            return Some(0.);
        }
        self.add(rate.dot.sum, x);

        if rate.dot.error != 0. {
            self.add(rate.dot.error, x);
        }

        Some((v * x).abs())
    }
}

pub(super) fn box_minimum(
    p: &Problem,
    vars: &Bounds,
    y: &[f64],
    tail: &[f64],
    cost: Option<f64>,
) -> (f64, f64) {
    // A small fixed buffer covers short certificates and rays. The
    // scratch allocation, if needed, ends before exact replay.
    let n = p.num_vars();
    let estimate = {
        let mut local = [0.; 3 * 128];
        let mut large;
        let rates = if n <= 128 {
            &mut local[..3 * n]
        } else {
            large = vec![0.; 3 * n];
            &mut large[..]
        };

        let (sums, tail_rates) = rates.split_at_mut(n);
        let (errors, remainders) = tail_rates.split_at_mut(n);
        minimum::<false>(p, vars, y, tail, cost, [sums, errors, remainders])
    };
    (resolve(p, vars, y, tail, cost, estimate.0), estimate.1)
}

// Three independent arrays store the components of a FilteredDot.
// A finished simplex relaxation can lend all three without allocating.
pub(in crate::pdlp) struct BoxPrices<'a>(pub [&'a mut [f64]; 3]);

impl BoxPrices<'_> {
    pub(in crate::pdlp) fn lower_bound(
        &mut self,
        p: &Problem,
        vars: &Bounds,
        y: &[f64],
    ) -> Option<f64> {
        self.refined_bound(p, vars, y, &[])
    }

    pub(in crate::pdlp) fn refined_bound(
        &mut self,
        p: &Problem,
        vars: &Bounds,
        y: &[f64],
        tail: &[f64],
    ) -> Option<f64> {
        let (bound, _) = self.minimum(p, vars, y, tail, Some(p.sense().sign()));
        bound.is_finite().then_some(bound)
    }

    pub(in crate::pdlp) fn farkas(
        &mut self,
        p: &Problem,
        vars: &Bounds,
        ray: Vec<f64>,
    ) -> Option<crate::Certificate> {
        if ray.len() != p.num_rows() {
            return None;
        }
        if !p.cones().is_empty() || p.quadratic().is_some() {
            return super::farkas(p, vars, ray);
        }

        let y = super::checked_ray(ray, |y| {
            super::separation_gap(self.minimum(p, vars, y, &[], None))
        })?;
        Some(crate::Certificate::Infeasible { y })
    }

    fn minimum(
        &mut self,
        p: &Problem,
        vars: &Bounds,
        y: &[f64],
        tail: &[f64],
        cost: Option<f64>,
    ) -> (f64, f64) {
        let n = p.num_vars();

        if self.0.iter().any(|v| v.len() < n) {
            return box_minimum(p, vars, y, tail, cost);
        }

        // A Farkas ray starts from zero. For an objective bound
        // the signed costs overwrite all leading sums.
        debug_assert!(cost.is_none_or(|v| v == p.sense().sign()));
        let [sums, errors, remainders] = self.0.each_mut().map(|v| &mut v[..n]);

        if cost.is_none() {
            sums.fill(0.);
        }

        errors.fill(0.);
        remainders.fill(0.);
        let rates = [sums, errors, remainders];
        let (estimate, magnitude) = if tail.is_empty() {
            minimum::<true>(p, vars, y, tail, cost, rates)
        } else {
            minimum::<false>(p, vars, y, tail, cost, rates)
        };
        (resolve(p, vars, y, tail, cost, estimate), magnitude)
    }
}

fn resolve(
    p: &Problem,
    vars: &Bounds,
    y: &[f64],
    tail: &[f64],
    cost: Option<f64>,
    estimate: Option<f64>,
) -> f64 {
    estimate
        .or_else(|| {
            exact_minimum(p, vars, y, tail, cost.unwrap_or(0.), |terms| {
                rounded_dot(terms)
            })
        })
        .unwrap_or(f64::NEG_INFINITY)
}

fn minimum<const NO_TAIL: bool>(
    p: &Problem,
    vars: &Bounds,
    y: &[f64],
    tail: &[f64],
    cost: Option<f64>,
    rates: [&mut [f64]; 3],
) -> (Option<f64>, f64) {
    const UNBOUNDED: (Option<f64>, f64) = (Some(f64::NEG_INFINITY), f64::INFINITY);
    let n = p.num_vars();
    let [sums, errors, remainders] = rates.map(|v| &mut v[..n]);

    let size = n + p.num_rows();
    let factor = FilteredDot::factor(size);

    let mut gap = FilteredDot::default();

    if let Some(sign) = cost {
        if sign.abs() == 1. {
            gap.dot.sum = sign * p.offset();

            for (r, &c) in sums.iter_mut().zip(p.objective()) {
                *r = sign * c;
            }
        } else {
            gap.add(sign, p.offset());

            for (j, &c) in p.objective().iter().enumerate() {
                let mut r = FilteredDot::default();
                r.add(sign, c);
                sums[j] = r.dot.sum;
                errors[j] = r.dot.error;
                remainders[j] = r.remainders;
            }
        }
    }

    let mut magnitude = 0.;

    for (i, &v) in y.iter().enumerate() {
        let low = if NO_TAIL {
            0.
        } else {
            tail.get(i).copied().unwrap_or(0.)
        };

        if v == 0. && low == 0. {
            continue;
        }
        let rate = FilteredDot {
            dot: super::Dot { sum: v, error: low },
            remainders: 0.,
        };
        let Some(term) = gap.price(p.row_bounds(), i, rate, factor) else {
            return UNBOUNDED;
        };
        magnitude += term;
        let (indices, values) = p.constraints().row(i);

        for (&j, &a) in indices.iter().zip(values) {
            let j = j as usize;
            let mut r = FilteredDot {
                dot: super::Dot {
                    sum: sums[j],
                    error: errors[j],
                },
                remainders: remainders[j],
            };
            r.add(-v, a);

            if low != 0. {
                r.add(-low, a);
            }
            sums[j] = r.dot.sum;
            errors[j] = r.dot.error;
            remainders[j] = r.remainders;
        }
    }
    for j in 0..n {
        let rate = FilteredDot {
            dot: super::Dot {
                sum: sums[j],
                error: errors[j],
            },
            remainders: remainders[j],
        };
        let Some(term) = gap.price(vars, j, rate, factor) else {
            return UNBOUNDED;
        };
        magnitude += term;
    }

    (gap.rounded(size), magnitude)
}

pub(super) fn strict_separation(p: &Problem, y: &[f64]) -> bool {
    exact_minimum(p, p.var_bounds(), y, &[], 0., |terms| {
        product_sum_sign(terms).is_gt()
    })
    .unwrap_or(false)
}

fn exact_minimum<T>(
    p: &Problem,
    vars: &Bounds,
    y: &[f64],
    tail: &[f64],
    sign: f64,
    evaluate: impl FnOnce(&mut dyn Iterator<Item = [f64; 3]>) -> T,
) -> Option<T> {
    if !y.iter().chain(tail).all(|v| v.is_finite()) {
        return None;
    }

    let endpoint = |bounds: &Bounds, i: usize, order: Ordering| {
        let v = match order {
            Ordering::Less => bounds.upper()[i],
            Ordering::Equal => 0.,
            Ordering::Greater => bounds.lower()[i],
        };
        v.is_finite().then_some(v)
    };

    let prices = |i: usize| [y[i], tail.get(i).copied().unwrap_or(0.)];

    if y.len() != p.num_rows() {
        return None;
    }

    // A cancelling pair contributes exactly zero to the rates
    // and to the final dot product. Every other row needs one side.
    let active = || {
        (0..y.len()).filter(|&i| {
            let [v, lo] = prices(i);
            v != -lo
        })
    };

    let side = |i: usize| {
        let [v, lo] = prices(i);
        let b = p.row_bounds();

        if v > -lo { b.lower()[i] } else { b.upper()[i] }
    };

    // Merge the already sorted CSR rows by column. Each nonempty
    // priced row waits in just one list, the column of its next term.
    // The accumulator sums products exactly, so row order is immaterial.
    // CSR dimensions and offsets fit u32. A row index is always < END.
    const END: u32 = u32::MAX;
    let a = p.constraints();

    let mut head = vec![END; p.num_vars()];
    let mut cursors = Vec::with_capacity(y.len().min(a.nnz()));

    for i in active() {
        if !side(i).is_finite() {
            return None;
        }
        let start = a.row_ptr()[i];

        if start < a.row_ptr()[i + 1] {
            let j = a.col_idx()[start as usize] as usize;
            let next = std::mem::replace(&mut head[j], cursors.len() as u32);
            cursors.push((i as u32, start, next));
        }
    }

    let mut x = Vec::with_capacity(p.num_vars());

    for (j, &c) in p.objective().iter().enumerate() {
        let mut current = head[j];

        if current == END && (sign == 0. || c == 0.) {
            x.push(0.);
            continue;
        }

        let terms = std::iter::from_fn(|| {
            if current == END {
                return None;
            }
            let slot = current;
            let (i, k, next) = &mut cursors[slot as usize];
            current = *next;
            let value = a.values()[*k as usize];
            *k += 1;

            if *k < a.row_ptr()[*i as usize + 1] {
                let col = a.col_idx()[*k as usize] as usize;
                debug_assert!(col > j);
                *next = std::mem::replace(&mut head[col], slot);
            }

            Some(prices(*i as usize).map(|v| [-v, value]))
        });
        let order = product_sum_sign(terms.flatten().chain([[sign, c]]));
        x.push(endpoint(vars, j, order)?);
    }

    let cost = p.objective().iter().zip(&x).map(|(&c, &v)| [sign, c, v]);
    // The scan above checked that every selected endpoint is finite.
    // Reusing the prices here avoids a second vector of row bounds.
    let rows = active().flat_map(|i| {
        let rhs = side(i);
        let (ids, row) = p.constraints().row(i);
        let x = &x;
        let y = prices(i);
        let terms = ids
            .iter()
            .zip(row)
            .flat_map(move |(&j, &a)| y.map(|v| [-v, a, x[j as usize]]));

        terms.chain(y.map(|v| [v, rhs, 1.]))
    });

    Some(evaluate(&mut cost.chain(rows).chain([[
        sign,
        p.offset(),
        1.,
    ]])))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Certificate, Csr};

    #[test]
    fn exact_endpoints_match_column_dots_with_sparse_prices_and_tails() {
        let mut state = 0x5c760a7u64;
        let mut draw = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            state >> 32
        };

        let pool = [0., -0., 1., -1., -2., 3., 1e240, -1e240, 1e-310, -1e-310];
        let mut sample = || pool[draw() as usize % pool.len()];

        for (m, n) in [(0, 13), (125, 1), (3, 93), (49, 41), (150, 270)] {
            let mut rows = Vec::new();

            for i in 0..m {
                for j in 0..n {
                    if i % 7 != 0 && j % 13 != 0 && sample() == 0. {
                        rows.push((i, j, sample()));
                    }
                }
            }

            let p = Problem::minimize(
                (0..n).map(|_| sample()).collect(),
                Csr::from_triplets(m, n, rows).unwrap(),
                Bounds::new(vec![-5.; m], vec![8.; m]).unwrap(),
                Bounds::new(vec![-3.; n], vec![7.; n]).unwrap(),
            )
            .unwrap();

            let cols = p.constraints().transpose();

            for sign in [0., 1., -1.] {
                for t in [0, m / 2, m] {
                    let y = (0..m)
                        .map(|k| if k % 2 == 0 { 0. } else { sample() })
                        .collect::<Vec<_>>();

                    let tail = (0..t)
                        .map(|k| if k % 3 == 0 { -y[k] } else { sample() })
                        .collect::<Vec<_>>();
                    let terms = exact_minimum(&p, p.var_bounds(), &y, &tail, sign, |terms| {
                        terms.collect::<Vec<_>>()
                    })
                    .unwrap();
                    // Each objective term records the chosen endpoint.
                    let mut expected_dot = terms[..n].to_vec();
                    let x: Vec<_> = expected_dot.iter().map(|v| v[2]).collect();

                    for (j, &v) in x.iter().enumerate() {
                        let (ids, a) = cols.row(j);
                        let terms = ids.iter().zip(a).flat_map(|(&k, &w)| {
                            let i = k as usize;
                            [[-y[i], w], [-tail.get(i).copied().unwrap_or(0.), w]]
                        });

                        let expected =
                            match product_sum_sign(terms.chain([[sign, p.objective()[j]]])) {
                                Ordering::Greater => -3.,
                                Ordering::Less => 7.,
                                Ordering::Equal => 0.,
                            };
                        assert_eq!(v, expected, "col {j} in {m} by {n} with {t} tails");
                    }
                    // Replay all prices, including zero and cancelling pairs.
                    for (i, &v) in y.iter().enumerate() {
                        let lo = tail.get(i).copied().unwrap_or(0.);
                        let rhs = if v < -lo {
                            8.
                        } else if v > -lo {
                            -5.
                        } else {
                            0.
                        };

                        let (ids, row) = p.constraints().row(i);

                        for (&j, &a) in ids.iter().zip(row) {
                            for q in [v, lo] {
                                expected_dot.push([-q, a, x[j as usize]]);
                            }
                        }
                        expected_dot.extend([[v, rhs, 1.], [lo, rhs, 1.]]);
                    }
                    assert_eq!(
                        rounded_dot(terms.iter().copied()),
                        rounded_dot(expected_dot.iter().copied())
                    );
                    assert_eq!(
                        product_sum_sign(terms.into_iter()),
                        product_sum_sign(expected_dot.into_iter())
                    );
                }
            }
        }
    }

    #[test]
    fn farkas_reuses_columns_after_objectives_and_failed_rays() {
        let mut scratch = [[f64::NAN; 256]; 3];
        let mut work = BoxPrices(scratch.each_mut().map(|v| &mut v[..]));

        for n in [41, 256, 257, 129, 12, 212] {
            let p = Problem::minimize(
                vec![3.; n],
                Csr::from_triplets(2, n, (0..n).flat_map(|j| [(0, j, 1.), (1, j, -1.)])).unwrap(),
                Bounds::at_least(vec![3., -2.]).unwrap(),
                Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
            )
            .unwrap();
            let b = p.var_bounds();

            for y in [
                [1., 1.],
                [1., 0.],
                [0., 0.],
                [0., 1.],
                [3., 3.],
                [1e-25, 1e-25],
                [1., -1.],
            ] {
                let bound = work.lower_bound(&p, b, &y);
                assert_eq!(bound, super::super::lower_bound(&p, b, &y));
                let a = work.farkas(&p, b, y.to_vec());
                let expected = super::super::farkas(&p, b, y.to_vec());
                assert_eq!(a, expected);
            }
            assert!(work.farkas(&p, b, vec![1.]).is_none());
        }
    }

    #[test]
    fn box_prices_reset_after_an_unbounded_or_different_sized_problem() {
        let mut scratch = [[f64::NAN; 512]; 3];
        let mut work = BoxPrices(scratch.each_mut().map(|v| &mut v[..]));

        for n in [129, 128, 512, 513, 57, 300, 129] {
            let p = Problem::maximize(
                vec![-1.; n],
                Csr::from_triplets(1, n, (0..n).map(|j| (0, j, 2.))).unwrap(),
                Bounds::equal_to(vec![3.]).unwrap(),
                Bounds::new(vec![-1.; n], vec![2.; n]).unwrap(),
            )
            .unwrap()
            .with_offset(-3.)
            .unwrap();
            assert_eq!(work.lower_bound(&p, &Bounds::free(n), &[1.]), None);
            assert_eq!(
                work.lower_bound(&p, p.var_bounds(), &[0.]),
                Some(3. - n as f64)
            );
            assert_eq!(work.lower_bound(&p, p.var_bounds(), &[0.5]), Some(4.5));
            assert_eq!(
                work.lower_bound(&p, p.var_bounds(), &[1.]),
                Some(6. - 2. * n as f64)
            );
            assert_eq!(
                work.lower_bound(&p, p.var_bounds(), &[-0.5]),
                Some(1.5 - 2. * n as f64)
            );
        }
    }

    #[test]
    fn borrowed_rates_match_fresh_rates_through_cancellation_and_exact_replay() {
        let n = 155;
        let mut storage = [[f64::INFINITY; 155]; 3];
        let mut work = BoxPrices(storage.each_mut().map(|v| &mut v[..]));
        let wide = 2f64.powi(200);
        let tiny = 2f64.powi(-800);
        let row = [wide, 1., -wide, tiny, -tiny];

        for sense in [Problem::minimize, Problem::maximize] {
            let p = sense(
                (0..n).map(|j| if j % 2 == 0 { 1. } else { -2. }).collect(),
                Csr::from_triplets(
                    5,
                    n,
                    (0..n).flat_map(|j| row.into_iter().enumerate().map(move |(i, v)| (i, j, v))),
                )
                .unwrap(),
                Bounds::equal_to(vec![0.; 5]).unwrap(),
                Bounds::new(vec![-3.; n], vec![2.; n]).unwrap(),
            )
            .unwrap();

            for y in [
                [1.; 5],
                [1., 1., 1., 0., tiny],
                [0., 1., 0., 0., 0.],
                [1., 1., 1., 1., 0.],
                [-1., 0., -1., 1., 1.],
            ] {
                for tail in [&[][..], &[tiny, 0., 0.], &[0., 1e-18, 0., 1., -1.]] {
                    let b = p.var_bounds();
                    let cost = p.sense().sign();
                    let v = box_minimum(&p, b, &y, tail, Some(cost)).0;
                    let found = work.refined_bound(&p, b, &y, tail).unwrap();
                    assert_eq!(found.to_bits(), v.to_bits());
                    let exact =
                        exact_minimum(&p, b, &y, tail, cost, |terms| rounded_dot(terms)).unwrap();
                    assert_eq!(found.to_bits(), exact.to_bits());
                }
            }
        }
    }

    #[test]
    fn a_separating_ray_must_cancel_exactly_on_free_columns() {
        let a = 2_f64.powi(200);
        let model = |last| {
            let entries = [a, 1., -1., last]
                .into_iter()
                .enumerate()
                .flat_map(|(i, v)| [(i, 0, v), (i, 1, v)]);
            Problem::minimize(
                vec![1., 2.],
                Csr::from_triplets(4, 2, entries).unwrap(),
                Bounds::at_least(vec![1., 0., 0., 0.]).unwrap(),
                Bounds::free(2),
            )
            .unwrap()
        };

        let ray = Certificate::Infeasible { y: vec![1.; 4] };
        assert!(ray.verify(&model(-a)));
        assert!(!ray.verify(&model((-a).next_up())));
    }

    #[test]
    fn cancellation_in_a_reduced_cost_still_selects_the_correct_endpoint() {
        let a = 2_f64.powi(120);
        let b = 2_f64.powi(60);
        let terms = [a, b, 1., -b, -a];
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(5, 1, terms.into_iter().enumerate().map(|(i, v)| (i, 0, v)))
                .unwrap(),
            Bounds::equal_to(vec![0.; 5]).unwrap(),
            Bounds::new(vec![-2.], vec![3.]).unwrap(),
        )
        .unwrap();

        let lower =
            |vars, prices: &[f64], tail: &[f64]| box_minimum(&p, vars, prices, tail, Some(1.)).0;
        assert_eq!(lower(p.var_bounds(), &[1.; 5], &[]), -3.);
        assert_eq!(lower(p.var_bounds(), &[-1.; 5], &[]), -2.);
        assert_eq!(
            lower(p.var_bounds(), &[1.; 5], &[0., 0., -0.5, 0., 0.]),
            -1.5
        );
        assert_eq!(lower(&Bounds::free(1), &[1.; 5], &[]), f64::NEG_INFINITY);
    }

    #[test]
    fn a_tiny_product_can_matter_after_endpoint_scaling() {
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(1, 1, [(0, 0, 2_f64.powi(-800))]).unwrap(),
            Bounds::equal_to(vec![0.]).unwrap(),
            Bounds::new(vec![0.], vec![2_f64.powi(800)]).unwrap(),
        )
        .unwrap();

        let y = [2_f64.powi(-600)];
        assert_eq!(box_minimum(&p, p.var_bounds(), &y, &[], Some(1.)).0, -y[0]);
    }
}
