//! Consecutive integer endpoints are a binary variable in different
//! coordinates. Move them together only when every right hand side
//! and the objective constant are still represented exactly.

use super::{Bounds, Problem, exact, product, shift};
use crate::scalar::products::{product_sum_sign, rounded_dot};

// Keep the common case of exact changes cheap. When a partial sum
// rounds, the complete dot product may still be representable.
pub(in crate::pdlp::milp) fn shifted(
    side: f64,
    terms: impl Iterator<Item = [f64; 2]> + Clone,
) -> Option<f64> {
    if side.is_infinite() {
        return Some(side);
    }

    if let Some(value) = terms.clone().try_fold(side, |current, [a, b]| {
        shift(current, if a == 1. { b } else { exact(product(a, b))? })
    }) {
        return Some(value);
    }

    let signed = terms.map(|[a, b]| [-a, b]).chain([[1., side]]);
    let value = rounded_dot(signed.clone());
    (value.is_finite() && product_sum_sign(signed.chain([[-1., value]])).is_eq()).then_some(value)
}

pub(in crate::pdlp::milp) fn consecutive(lo: f64, hi: f64) -> bool {
    hi - lo == 1. && lo.fract() == 0. && hi.fract() == 0.
}

pub(in crate::pdlp::milp) fn translate(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Problem> {
    let vars = p.var_bounds();
    let lower = vars.lower();
    let upper = vars.upper();
    let moved = |j: usize| {
        let l = lower[j];
        l != 0. && consecutive(l, upper[j])
    };

    if !ids.iter().any(|&j| j < lower.len() && moved(j))
        || p.quadratic().is_some()
        || !p.cones().is_empty()
        || stop()
    {
        return None;
    }

    let mut lo = lower.to_vec();
    let mut hi = upper.to_vec();

    for &j in ids {
        if j >= lo.len() {
            return None;
        }
        if moved(j) {
            lo[j] = 0.;
            hi[j] = 1.;
        }
    }

    let term =
        |j: usize, value: f64| (lo[j] != lower[j] && value != 0.).then_some([lower[j], value]);

    let offset = shifted(
        p.offset(),
        p.objective()
            .iter()
            .enumerate()
            .filter_map(|(j, &c)| term(j, -c)),
    )?;

    let total = super::total_column(p);
    let mut a = p.row_bounds().lower().to_vec();
    let mut b = p.row_bounds().upper().to_vec();

    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let (cols, values) = p.constraints().row(i);
        let terms = cols
            .iter()
            .zip(values)
            .filter_map(|(&j, &v)| term(j as usize, v));
        a[i] = shifted(a[i], terms.clone())?;
        b[i] = shifted(b[i], terms)?;

        // If a translated price equation would round the constant
        // when eliminating its free column, recover direct costs
        // first. The structural retry can still change coordinates.
        if a[i] == b[i]
            && a[i] != p.row_bounds().lower()[i]
            && let Some(j) = total
            && let Ok(k) = cols.binary_search(&(j as u32))
        {
            super::singletons::direct_cost(p, j, values[k], a[i])?;
        }
    }

    // Only bounds and the constant moved. Keep the existing matrix,
    // objective coefficients, column order and branching history.
    let mut model = p.clone().with_offset(offset).ok()?;
    model.set_var_bounds(Bounds::new(lo, hi).ok()?).ok()?;
    model.set_row_bounds(Bounds::new(a, b).ok()?).ok()?;
    Some(model)
}

pub(in crate::pdlp::milp) fn move_point(from: &Problem, to: &Problem, x: &mut [f64]) {
    let before = from.var_bounds().lower();
    let after = to.var_bounds().lower();

    for ((value, &a), &b) in x.iter_mut().zip(before).zip(after) {
        if a != b {
            *value += b - a;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Csr;

    #[test]
    fn both_bounds_and_offsets_must_survive_without_rounding() {
        let p = Problem::minimize(
            vec![0.1, 0.1, 3.],
            Csr::from_triplets(
                2,
                3,
                [
                    (0, 0, 0.1),
                    (0, 1, 0.1),
                    (1, 0, 2.),
                    (1, 1, 4.),
                    (1, 2, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(vec![f64::NEG_INFINITY, 1.], vec![1., 8.]).unwrap(),
            Bounds::new(vec![-3., 3., 5.], vec![-2., 4., 6.]).unwrap(),
        )
        .unwrap()
        .with_offset(0.125)
        .unwrap();
        // The individual products round, but the paired ones cancel.
        let moved = translate(&p, &[1, 0, 1], || false).unwrap();
        assert_eq!(moved.var_bounds().lower(), &[0., 0., 5.]);
        assert_eq!(moved.var_bounds().upper(), &[1., 1., 6.]);
        assert_eq!(moved.row_bounds().lower(), &[f64::NEG_INFINITY, -5.]);
        assert_eq!(moved.row_bounds().upper(), &[1., 2.]);
        assert_eq!(moved.offset(), 0.125);
        assert!(std::ptr::eq(p.constraints(), moved.constraints()));
        assert!(std::ptr::eq(p.objective(), moved.objective()));
        assert!(translate(&p, &[1], || false).is_none());
        assert!(translate(&p, &[0, 1], || true).is_none());
        assert!(translate(&p, &[0, 3], || false).is_none());
        assert!(translate(&moved, &[1, 0], || false).is_none());
        let mut no_cost = p.clone();
        no_cost.set_objective(vec![0.; 3]).unwrap();
        assert!(translate(&no_cost, &[1], || false).is_none());

        let mut x = [-2., 3., 5.5];
        move_point(&p, &moved, &mut x);
        assert_eq!(x, [1., 0., 5.5]);
        move_point(&moved, &p, &mut x);
        assert_eq!(x, [-2., 3., 5.5]);
    }

    #[test]
    fn defer_a_shift_that_would_prevent_recovering_direct_prices() {
        let p = Problem::minimize(
            vec![0., 1.],
            Csr::from_triplets(1, 2, [(0, 0, -0.1), (0, 1, 1.)]).unwrap(),
            Bounds::equal_to(vec![0.]).unwrap(),
            Bounds::new(vec![1., f64::NEG_INFINITY], vec![2., f64::INFINITY]).unwrap(),
        )
        .unwrap()
        .with_offset(0.2)
        .unwrap();

        // z = 0.1 x. Translating first creates an inexact constant
        // 0.1 + 0.2 when eliminating z, even though its new RHS fits.
        assert!(translate(&p, &[0], || false).is_none());
        let direct = super::super::project(&p, &[0], || false).unwrap();
        assert_eq!(direct.problem.offset(), 0.2);
        assert_eq!(direct.problem.objective(), &[0.1]);

        let p = p.with_offset(0.1).unwrap();
        let moved = translate(&p, &[0], || false).unwrap();
        let direct = super::super::project(&moved, &[0], || false).unwrap();
        assert_eq!(direct.problem.offset(), 0.2);
        assert_eq!(direct.problem.objective(), &[0.1]);
    }

    #[test]
    fn only_exact_consecutive_integer_endpoints_change() {
        let large = (1_u64 << 53) as f64;
        let lo = [1.5, 0., -large, large, -1., -7., f64::NEG_INFINITY];
        let hi = [2.5, 1., -large + 1., large + 2., 0., -5., f64::INFINITY];
        let p = Problem::minimize(
            vec![0.; 7],
            Csr::from_triplets(0, 7, []).unwrap(),
            Bounds::equal_to(vec![]).unwrap(),
            Bounds::new(lo.to_vec(), hi.to_vec()).unwrap(),
        )
        .unwrap();
        let normal = translate(&p, &[0, 1, 2, 3, 4, 5, 6], || false).unwrap();
        assert_eq!(
            normal.var_bounds().lower(),
            &[1.5, 0., 0., large, 0., -7., f64::NEG_INFINITY]
        );
        let mut x = [2., 0., 1., large, 1., -5., 0.];
        move_point(&normal, &p, &mut x);
        assert_eq!(x, [2., 0., -large + 1., large, 0., -5., 0.]);
    }
}
