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
    const UNBOUNDED: (f64, f64) = (f64::NEG_INFINITY, f64::INFINITY);
    let size = p.num_vars() + p.num_rows();
    let factor = FilteredDot::factor(size);

    let mut reduced = vec![FilteredDot::default(); p.num_vars()];
    let mut gap = FilteredDot::default();

    if let Some(sign) = cost {
        if sign.abs() == 1. {
            gap.dot.sum = sign * p.offset();

            for (r, &c) in reduced.iter_mut().zip(p.objective()) {
                r.dot.sum = sign * c;
            }
        } else {
            gap.add(sign, p.offset());

            for (r, &c) in reduced.iter_mut().zip(p.objective()) {
                r.add(sign, c);
            }
        }
    }

    let mut magnitude = 0.;

    for (i, &v) in y.iter().enumerate() {
        let low = tail.get(i).copied().unwrap_or(0.);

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
            let r = &mut reduced[j as usize];
            r.add(-v, a);

            if low != 0. {
                r.add(-low, a);
            }
        }
    }
    for (j, rate) in reduced.into_iter().enumerate() {
        let Some(term) = gap.price(vars, j, rate, factor) else {
            return UNBOUNDED;
        };
        magnitude += term;
    }

    let bound = gap.rounded(size).or_else(|| {
        exact_minimum(p, vars, y, tail, cost.unwrap_or(0.), |terms| {
            rounded_dot(terms)
        })
    });

    (bound.unwrap_or(f64::NEG_INFINITY), magnitude)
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
    let transposed = p.constraints().transpose();
    let mut x = Vec::with_capacity(p.num_vars());

    for (j, &c) in p.objective().iter().enumerate() {
        let (ids, row) = transposed.row(j);
        let terms = ids
            .iter()
            .zip(row)
            .flat_map(|(&i, &a)| prices(i as usize).map(|v| [-v, a]));
        let order = product_sum_sign(terms.chain([[sign, c]]));
        x.push(endpoint(vars, j, order)?);
    }

    let mut z = Vec::with_capacity(y.len());

    for (i, &v) in y.iter().enumerate() {
        let lo = tail.get(i).copied().unwrap_or(0.);
        z.push(endpoint(p.row_bounds(), i, v.partial_cmp(&-lo)?)?);
    }

    let cost = p.objective().iter().zip(&x).map(|(&c, &v)| [sign, c, v]);
    let rows = z.iter().enumerate().flat_map(|(i, &rhs)| {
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
