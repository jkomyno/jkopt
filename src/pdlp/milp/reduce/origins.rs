//! Move integral lower bounds to zero only when every transformed
//! row side and the price constant are represented exactly.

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

pub(in crate::pdlp::milp) fn movable(lo: f64, hi: f64) -> bool {
    // All integers in both finite intervals must stay representable.
    // Two consecutive endpoints can also sit at the edge of binary64.
    lo != 0.
        && (consecutive(lo, hi)
            || (lo < hi
                && lo.fract() == 0.
                && lo.abs() <= super::MAX / 2.
                && (hi == f64::INFINITY || hi.fract() == 0. && hi.abs() <= super::MAX / 2.)))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::pdlp::milp) enum Translation {
    None,
    Early,
    Retry,
}

fn domains(p: &Problem, width: f64, columns: impl Iterator<Item = usize>) -> [usize; 2] {
    let v = p.var_bounds();
    let mut n = [0usize; 2];

    for j in columns {
        let (lo, hi) = (v.lower()[j], v.upper()[j]);

        if p.objective()[j] == 0. && hi - lo == width && (lo == 0. || movable(lo, hi)) {
            n[usize::from(lo != 0.)] += 1;
        }
    }
    n
}

// Delay changing positive release dates if the model has a
// native cost on a wider domain. A schedule or network reader
// can use those dates directly. A negative start, shifted switch
// or price constant can disguise the original units. If all costs
// are on switches (including plain feasibility), restore the wide
// columns before eliminating fixed variables or running an LP.
pub(in crate::pdlp::milp) fn translation(p: &Problem, ids: &[usize]) -> Translation {
    let v = p.var_bounds();
    let mut moved = false;
    let mut free = 0usize;
    let (mut width, mut votes) = (0., 0usize);

    for ((&l, &h), &c) in v.lower().iter().zip(v.upper()).zip(p.objective()) {
        if movable(l, h) {
            if p.offset() != 0. || l < 0. || consecutive(l, h) {
                return Translation::Early;
            }

            moved = true;

            // Check repeated unpriced domains separately. A priced
            // shift already has a second signal in the cost offset.
            if c != 0. {
                continue;
            }

            // Find the only possible majority width in one pass.
            free += 1;
            let span = h - l;

            if votes == 0 {
                width = span;
            }
            if width == span {
                votes += 1;
            } else {
                votes -= 1;
            }
        }
    }

    if !moved {
        return Translation::None;
    }

    // Restoring a common domain can expose a whole family of
    // equivalent columns at once. Require an actual majority and
    // a matching zero-based domain of the same kind.
    if votes != 0 {
        let [zero, positive] = domains(p, width, 0..p.num_vars());

        if zero != 0 && positive > free / 2 {
            // The public entry point validates the input indices in
            // search, after deciding how to prepare the coordinates.
            let [a, b] = domains(p, width, ids.iter().copied().filter(|&j| j < v.len()));

            if (a != 0 && b != 0) || (a < zero && b < positive) {
                return Translation::Early;
            }
        }
    }

    if p.objective().iter().enumerate().any(|(j, &c)| {
        c != 0. && v.lower()[j] < v.upper()[j] && !consecutive(v.lower()[j], v.upper()[j])
    }) {
        Translation::Retry
    } else {
        Translation::Early
    }
}

pub(in crate::pdlp::milp) fn translate(
    p: &Problem,
    ids: &[usize],
    hint: Option<&[f64]>,
    tolerance: f64,
    stop: impl Fn() -> bool,
) -> Option<Problem> {
    let vars = p.var_bounds();
    let lower = vars.lower();
    let upper = vars.upper();

    if ids.is_empty() || p.quadratic().is_some() || !p.cones().is_empty() || stop() {
        return None;
    }

    // Keep a supplied feasible point exactly representable in both
    // coordinate systems, even when it is very near zero.
    let moved = |j: usize| {
        movable(lower[j], upper[j]) && hint.is_none_or(|x| shift(x[j], lower[j]).is_some())
    };

    let first = (0..lower.len()).find(|&j| moved(j))?;
    // A very distant origin can erase a fractional solution near
    // zero even if the new row side is exact (e.g. 3x = 1).
    // Only integer coordinates can safely ignore this spacing.
    // Keep broad integer domains in the input coordinates when
    // the total can skip entire feasible prices. A full recentering
    // then changes the search without improving the precision of
    // the lifted total. Two-point domains still expose switches.
    let narrow = super::singletons::coarse_total(p, ids, tolerance, &stop).is_some();
    let mut lo = lower.to_vec();
    let mut count = 0;

    if !narrow {
        for (j, l) in lo.iter_mut().enumerate().skip(first) {
            if l.abs() * f64::EPSILON <= tolerance && moved(j) {
                *l = 0.;
                count += 1;
            }
        }
    }

    for &j in ids {
        let l = lo.get_mut(j)?;

        if *l != 0. && moved(j) && (!narrow || consecutive(*l, upper[j])) {
            *l = 0.;
            count += 1;
        }
    }

    if count == 0 {
        return None;
    }

    let mut a = vec![0.; p.num_rows()];

    let mut b = vec![0.; p.num_rows()];
    let offset = if let Some(value) = constants(p, &lo, &mut a, &mut b, &stop) {
        value
    } else {
        // A later sign change can cancel an inexact constant. Leave
        // the two-point domains for that pass, then try them alone.
        let mut bits = 0;

        for &j in ids {
            if lo[j] != lower[j] && consecutive(lower[j], upper[j]) {
                lo[j] = lower[j];
                bits += 1;
            }
        }
        if bits == 0 || bits == count || stop() {
            return None;
        }

        // A wide shift can use up the rounding room needed to
        // reverse a switch later. Keep the two changes together
        // wherever they affect the same side or objective constant.
        if let Some(value) = constants(p, &lo, &mut a, &mut b, &stop)
            && independent(p, &lo, &a, &b, value)
        {
            value
        } else {
            lo.copy_from_slice(lower);

            for &j in ids {
                if consecutive(lower[j], upper[j]) && moved(j) {
                    lo[j] = 0.;
                }
            }
            constants(p, &lo, &mut a, &mut b, &stop)?
        }
    };

    let mut hi = upper.to_vec();

    for ((h, &x), &y) in hi.iter_mut().zip(lower).zip(&lo) {
        if x != y {
            *h -= x;
        }
    }

    // The matrix and objective coefficients remain shared.
    let mut model = p.clone().with_offset(offset).ok()?;
    model.set_var_bounds(Bounds::new(lo, hi).ok()?).ok()?;
    model.set_row_bounds(Bounds::new(a, b).ok()?).ok()?;
    Some(model)
}

// Moving wide variables alone must leave room to choose either
// endpoint of each pending switch. Count ticks at the finest binary
// scale of the new side and its coefficients. Endpoints are integers,
// so all partial sums below this magnitude are exactly representable.
fn fits(side: f64, scale: f64, terms: impl Iterator<Item = (f64, f64)> + Clone) -> bool {
    if side.is_infinite() || terms.clone().next().is_none() {
        return true;
    }

    let values =
        std::iter::once(Some(side)).chain(terms.clone().map(|(c, _)| exact(product(scale, c))));

    let Some(tick) = super::super::units::price_unit(values) else {
        return false;
    };

    let size = terms.fold(side.abs(), |s, (c, bound)| s + (scale * c).abs() * bound);

    size <= tick * (1u64 << 52) as f64
}

fn independent(p: &Problem, lo: &[f64], a: &[f64], b: &[f64], offset: f64) -> bool {
    let v = p.var_bounds();
    let pending = |j: usize, c: f64| {
        let h = v.upper()[j];
        (lo[j] != 0. && c != 0. && consecutive(lo[j], h)).then_some((c, lo[j].abs().max(h.abs())))
    };

    if offset != p.offset()
        && !fits(
            offset,
            1.,
            p.objective()
                .iter()
                .enumerate()
                .filter_map(|(j, &c)| pending(j, c)),
        )
    {
        return false;
    }

    let rows = p.row_bounds();
    let total = super::total_column(p);

    (0..p.num_rows()).all(|i| {
        if a[i] == rows.lower()[i] && b[i] == rows.upper()[i] {
            return true;
        }
        let (cols, values) = p.constraints().row(i);
        let terms = cols
            .iter()
            .zip(values)
            .filter_map(|(&j, &c)| pending(j as usize, c));

        if fits(a[i], 1., terms.clone()) && fits(b[i], 1., terms.clone()) {
            return true;
        }

        // A price equation can have a very fine grid even when its
        // constant cancels the objective offset. Test the direct costs
        // that would survive substitution. The projection still checks
        // the column and each product before eliminating anything.
        if a[i] == b[i]
            && let Some(j) = total
            && let Ok(k) = cols.binary_search(&(j as u32))
            && let Some((rate, cost)) = super::singletons::direct_cost(p, j, values[k], a[i])
        {
            return fits(cost, rate, terms);
        }
        false
    })
}

fn constants(
    p: &Problem,
    lo: &[f64],
    a: &mut [f64],
    b: &mut [f64],
    stop: &impl Fn() -> bool,
) -> Option<f64> {
    let lower = p.var_bounds().lower();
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

    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        let (cols, values) = p.constraints().row(i);
        let terms = cols
            .iter()
            .zip(values)
            .filter_map(|(&j, &v)| term(j as usize, v));
        a[i] = shifted(p.row_bounds().lower()[i], terms.clone())?;
        b[i] = shifted(p.row_bounds().upper()[i], terms)?;

        // If a translated price equation would round the constant
        // when eliminating its free column, recover direct costs
        // first. The structural retry can still change coordinates.
        // A shared multiplier can prevent price/pivot from fitting
        // even though side/pivot and the resulting charge are exact.
        // Try that order too, including a zero side.
        if a[i] == b[i]
            && a[i] != p.row_bounds().lower()[i]
            && let Some(j) = total
            && let Ok(k) = cols.binary_search(&(j as u32))
            && super::singletons::direct_cost(p, j, values[k], a[i]).is_none()
        {
            let at_zero = super::super::units::quotient(a[i], values[k])?;
            let charge = exact(product(at_zero, p.objective()[j]))?;
            exact(super::sum(offset, charge))?;
        }
    }

    Some(offset)
}

// An exact translation of the model can still round a fractional
// solution. Round priced coordinates toward the less favorable cost.
// The caller checks the new point and the original optimality gap.
pub(in crate::pdlp::milp) fn move_point(from: &Problem, to: &Problem, x: &mut [f64]) -> bool {
    let before = from.var_bounds().lower();
    let after = to.var_bounds().lower();
    let mut rounded = false;
    let sign = to.sense().sign();

    for (j, value) in x.iter_mut().enumerate() {
        if before[j] == after[j] {
            continue;
        }
        let delta = after[j] - before[j];
        let price = to.objective()[j] * sign;

        if price == 0. {
            *value += delta;
        } else {
            let (lo, hi) = super::sum(*value, delta);
            rounded |= lo != hi;
            *value = if price > 0. { hi } else { lo };
        }
    }

    rounded
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Csr;

    #[test]
    fn release_dates_can_wait_only_with_a_native_wide_cost() {
        use Translation::{Early, None, Retry};
        let model = |lo, hi, prices| {
            Problem::minimize(
                prices,
                Csr::from_triplets(0, 2, []).unwrap(),
                Bounds::equal_to(vec![]).unwrap(),
                Bounds::new(vec![lo, 0.], vec![hi, 1.]).unwrap(),
            )
            .unwrap()
        };

        let dates = model(3., 7., vec![1., 0.]);
        assert_eq!(translation(&dates, &[1]), Retry);
        assert_eq!(translation(&dates.with_offset(-3.).unwrap(), &[1]), Early);

        for (lo, hi, c, expected) in [
            (0., 7., [1., 0.], None),
            (3., 3., [1., 0.], None),
            (-2., 5., [1., 0.], Early),
            (3., 4., [1., 0.], Early),
            (3., 7., [0., 1.], Early),
            (3., 7., [0., 0.], Early),
        ] {
            assert_eq!(translation(&model(lo, hi, c.to_vec()), &[1]), expected);
        }
    }

    #[test]
    fn only_a_repeated_range_of_the_same_kind_merits_an_early_retry() {
        let model = |upper| {
            Problem::minimize(
                vec![0., 0., 0., 1.],
                Csr::from_triplets(0, 4, []).unwrap(),
                Bounds::equal_to(vec![]).unwrap(),
                Bounds::new(vec![0., 3., 5., 8.], upper).unwrap(),
            )
            .unwrap()
        };
        let p = model(vec![6., 9., 11., 16.]);
        assert_eq!(translation(&p, &[0, 1, 2]), Translation::Early);
        assert_eq!(translation(&p, &[3]), Translation::Early);
        assert_eq!(translation(&p, &[3, 9]), Translation::Early);
        assert_eq!(translation(&p, &[0]), Translation::Retry);
        let q = model(vec![6., 9., 13., 17.]);
        assert_eq!(translation(&q, &[3]), Translation::Retry);
    }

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
        let moved = translate(&p, &[1, 0, 1], None, 1e-8, || false).unwrap();
        assert_eq!(moved.var_bounds().lower(), &[0., 0., 0.]);
        assert_eq!(moved.var_bounds().upper(), &[1., 1., 1.]);
        assert_eq!(moved.row_bounds().lower(), &[f64::NEG_INFINITY, 0.]);
        assert_eq!(moved.row_bounds().upper(), &[1., 7.]);
        assert_eq!(moved.offset(), 15.125);
        assert!(std::ptr::eq(p.constraints(), moved.constraints()));
        assert!(std::ptr::eq(p.objective(), moved.objective()));
        let mut single = p.clone();
        single
            .set_var_bounds(Bounds::new(vec![-3., 3., 5.], vec![-3., 4., 5.]).unwrap())
            .unwrap();
        assert!(translate(&single, &[1], None, 1e-8, || false).is_none());
        assert!(translate(&p, &[0, 1], None, 1e-8, || true).is_none());
        assert!(translate(&p, &[0, 3], None, 1e-8, || false).is_none());
        assert!(translate(&moved, &[1, 0], None, 1e-8, || false).is_none());
        let mut no_cost = single;
        no_cost.set_objective(vec![0.; 3]).unwrap();
        assert!(translate(&no_cost, &[1], None, 1e-8, || false).is_none());

        let mut x = [-2., 3., 5.5];
        move_point(&p, &moved, &mut x);
        assert_eq!(x, [1., 0., 0.5]);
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
        assert!(translate(&p, &[0], None, 1e-8, || false).is_none());
        let direct = super::super::project(&p, &[0], || false).unwrap();
        assert_eq!(direct.problem.offset(), 0.2);
        assert_eq!(direct.problem.objective(), &[0.1]);

        let p = p.with_offset(0.1).unwrap();
        let moved = translate(&p, &[0], None, 1e-8, || false).unwrap();
        let direct = super::super::project(&moved, &[0], || false).unwrap();
        assert_eq!(direct.problem.offset(), 0.2);
        assert_eq!(direct.problem.objective(), &[0.1]);
    }

    #[test]
    fn only_a_price_off_the_reachable_grid_keeps_wide_integer_origins() {
        let model = |unit| {
            Problem::minimize(
                vec![0., 0., 1.],
                Csr::from_triplets(1, 3, [(0, 0, unit), (0, 1, -1.), (0, 2, 1.)]).unwrap(),
                Bounds::new(vec![2_f64.powi(30)], vec![2_f64.powi(30)]).unwrap(),
                Bounds::new(vec![4., 7., f64::NEG_INFINITY], vec![8., 8., f64::INFINITY]).unwrap(),
            )
            .unwrap()
        };

        // The translated side fits in both cases. Individual increments
        // of the first column can fall between adjacent price values.
        let small = 2_f64.powi(-24);

        for (rate, want) in [(small, 4.), (4. * small, 0.)] {
            let p = model(rate);
            let translated = translate(&p, &[0, 1], None, 1e-8, || false).unwrap();
            assert_eq!(
                translated.var_bounds().lower(),
                [want, 0., f64::NEG_INFINITY]
            );
            assert_eq!(
                translated.row_bounds().lower(),
                [2_f64.powi(30) + 7. - (4. - want) * rate]
            );
        }
        let p = model(small);

        for (ids, tol) in [(&[0, 1][..], 1e-5), (&[1][..], 1e-8)] {
            let translated = translate(&p, ids, None, tol, || false).unwrap();
            assert_eq!(translated.var_bounds().lower()[0], 0.);
        }
    }

    #[test]
    fn move_only_integral_endpoints_with_exact_widths() {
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
        let normal = translate(&p, &[0, 1, 2, 3, 4, 5, 6], None, 1e-8, || false).unwrap();
        assert_eq!(
            normal.var_bounds().lower(),
            &[1.5, 0., 0., large, 0., 0., f64::NEG_INFINITY]
        );
        let mut x = [2., 0., 1., large, 1., 2., 0.];
        move_point(&normal, &p, &mut x);
        assert_eq!(x, [2., 0., -large + 1., large, 0., -5., 0.]);
    }

    #[test]
    fn exact_price_cancellation_restores_room_for_either_switch_endpoint() {
        // x + y/10 + 2z = 0. Translating y alone leaves -0.1
        // on the right, which cannot absorb either endpoint of x.
        // Eliminating z first cancels this constant against the
        // offset, leaving the switch price on an integer grid.
        for rate in [-2., 2.] {
            for cancel in [true, false] {
                let p = Problem::minimize(
                    vec![0., 0., 2. * rate],
                    Csr::from_triplets(1, 3, [(0, 0, 1.), (0, 1, 0.1), (0, 2, 2.)]).unwrap(),
                    Bounds::equal_to(vec![0.]).unwrap(),
                    Bounds::new(vec![2., 1., f64::NEG_INFINITY], vec![3., 4., f64::INFINITY])
                        .unwrap(),
                )
                .unwrap()
                .with_offset(if cancel { 0.1 * rate } else { 0. })
                .unwrap();
                let q = translate(&p, &[0], None, 1e-8, || false).unwrap();
                let expected = if cancel { [2., 0.] } else { [0., 1.] };
                assert_eq!(&q.var_bounds().lower()[..2], &expected);

                if cancel {
                    let r = super::super::project(&q, &[0], || false).unwrap();
                    assert_eq!(r.problem.offset(), 0.);
                    assert_eq!(r.problem.objective(), &[-rate, -0.1 * rate]);
                }
            }
        }
    }

    #[test]
    fn keep_both_origins_when_moving_only_one_blocks_a_reversal() {
        // x in [-3,-2], y in [1,4]. In binary64, substituting
        // x = -2 - z into x/16 - y/8 <= 0.1 gives an exact side
        // of 0.225. Moving y alone is exact too. Doing both in
        // succession would require an inexact side of 0.35.
        let lower = vec![-3., 1.];
        let upper = vec![-2., 4.];
        let terms = [1. / 16., -1. / 8.];
        assert_eq!(shifted(0.1, [[-2., terms[0]]].into_iter()), Some(0.225));
        assert!(shifted(0.225, [[1., terms[1]]].into_iter()).is_none());

        for priced in [false, true] {
            let (c, a, sides, offset) = if priced {
                (
                    terms.map(|v| -v).to_vec(),
                    Csr::from_triplets(0, 2, []).unwrap(),
                    vec![],
                    0.1,
                )
            } else {
                (
                    vec![0.; 2],
                    Csr::from_triplets(1, 2, [(0, 0, terms[0]), (0, 1, terms[1])]).unwrap(),
                    vec![0.1],
                    0.,
                )
            };

            let p = Problem::minimize(
                c,
                a,
                Bounds::at_most(sides).unwrap(),
                Bounds::new(lower.clone(), upper.clone()).unwrap(),
            )
            .unwrap()
            .with_offset(offset)
            .unwrap();
            assert!(translate(&p, &[0, 1], None, 1e-8, || false).is_none());
        }
    }

    #[test]
    fn inexact_rows_can_prevent_just_one_class_of_translations() {
        for (coeff, expected) in [(0, [3., 0.]), (1, [0., -3.])] {
            let p = Problem::minimize(
                vec![1., 1.],
                Csr::from_triplets(1, 2, [(0, coeff, 0.1)]).unwrap(),
                Bounds::at_most(vec![0.]).unwrap(),
                Bounds::new(vec![3., -3.], vec![4., 9.]).unwrap(),
            )
            .unwrap();
            let moved = translate(&p, &[0, 0], None, 1e-8, || false).unwrap();
            assert_eq!(moved.var_bounds().lower(), &expected);
            assert_eq!(moved.row_bounds().upper(), &[0.]);
            assert_eq!(moved.offset(), -expected[0] - expected[1]);
        }
    }

    #[test]
    fn normalize_the_constant_before_applying_a_non_dyadic_price_ratio() {
        for multiplier in [3.5, -20., 1.25] {
            for side in [0., 1., -231.] {
                let b = multiplier * (side - 6.);
                let p = Problem::minimize(
                    vec![0., 1.],
                    Csr::from_triplets(1, 2, [(0, 0, -2. * multiplier), (0, 1, multiplier)])
                        .unwrap(),
                    Bounds::equal_to(vec![b]).unwrap(),
                    Bounds::new(vec![3., f64::NEG_INFINITY], vec![9., f64::INFINITY]).unwrap(),
                )
                .unwrap();
                let moved = translate(&p, &[0], None, 1e-8, || false).unwrap();
                assert_eq!(moved.row_bounds().upper(), &[side * multiplier]);
                assert_eq!(moved.offset(), 0.);

                // The exact normalized side must still add to the
                // original objective constant without rounding.
                if side != 0. {
                    let p = p.with_offset(f64::EPSILON / 4.).unwrap();
                    assert!(translate(&p, &[0], None, 1e-8, || false).is_none());
                }
            }
        }
    }

    #[test]
    fn a_fractional_hint_near_zero_keeps_its_original_precision() {
        let p = Problem::minimize(
            vec![1., 1.],
            Csr::from_triplets(0, 2, []).unwrap(),
            Bounds::equal_to(vec![]).unwrap(),
            Bounds::new(vec![-2., -7.], vec![f64::INFINITY, 9.]).unwrap(),
        )
        .unwrap();

        let mut hint = [f64::EPSILON / 4., -3.];
        let before = hint;
        let moved = translate(&p, &[1], Some(&hint), 1e-8, || false).unwrap();
        assert_eq!(moved.var_bounds().lower(), &[-2., 0.]);
        assert!(!move_point(&p, &moved, &mut hint));
        assert_eq!(hint, [before[0], 4.]);
        assert!(!move_point(&moved, &p, &mut hint));
        assert_eq!(hint, before);
    }
}
