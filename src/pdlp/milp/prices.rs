//! Row prices for finished and interrupted relaxations.
//! Check price bounds by independent box minimization. A separate
//! activation proof propagates zeros before pricing disjoint demands.

use super::{Bounds, Problem, certificate};

// Normalize to minimization. A wrong-sign price on a one-sided row
// would give an infinite endpoint in the independent box minimum.
pub(super) fn project(p: &Problem, prices: &mut [f64]) {
    let rows = p.row_bounds();

    for (i, y) in prices.iter_mut().enumerate() {
        *y *= p.sense().sign();

        if (*y > 0. && !rows.lower()[i].is_finite()) || (*y < 0. && !rows.upper()[i].is_finite()) {
            *y = 0.;
        }
    }
}

// The cheapest completion of every integer assignment lies on the cost grid.
// Recompute the dual minimum without the offset, rounding outwards after
// each fused operation. A one-ulp overestimate must never cross a multiple.
fn objective_cut(p: &Problem, vars: &Bounds, y: &[f64], step: f64) -> Option<f64> {
    let sign = p.sense().sign();
    let mut reduced: Vec<_> = p.objective().iter().map(|&c| [sign * c; 2]).collect();
    let mut lower = 0.;

    for (i, &price) in y.iter().enumerate() {
        if price == 0. {
            continue;
        }

        let rows = p.row_bounds();
        let rhs = if price > 0. {
            rows.lower()[i]
        } else {
            rows.upper()[i]
        };
        lower = price.mul_add(rhs, lower).next_down();
        let (cols, values) = p.constraints().row(i);

        for (&j, &a) in cols.iter().zip(values) {
            let [l, h] = &mut reduced[j as usize];

            // Widening an exact cancellation would charge an infinite
            // endpoint even though the reduced cost is zero.
            if a.abs() == 1. && *l == *h && *l == price * a {
                *l = 0.;
                *h = 0.;
            } else {
                *l = (-price).mul_add(a, *l).next_down();
                *h = (-price).mul_add(a, *h).next_up();
            }
        }
    }

    for (j, [l, h]) in reduced.into_iter().enumerate() {
        if !l.is_finite() || !h.is_finite() {
            return None;
        }
        if l == 0. && h == 0. {
            continue;
        }

        let at = |x: f64| {
            let cost = if x < 0. { h } else { l };

            if cost == 0. {
                lower
            } else {
                cost.mul_add(x, lower).next_down()
            }
        };
        let a = at(vars.lower()[j]);
        let b = at(vars.upper()[j]);

        if a.is_nan() || b.is_nan() {
            return None;
        }
        lower = a.min(b);
    }

    if !lower.is_finite() || lower.abs() > (1_u64 << 51) as f64 {
        return None;
    }

    let offset = sign * p.offset();

    if step.fract() != 0. {
        use super::rounding::{product, quotient, sum};

        // An inexact quotient must never round up past an attainable cost.
        let units = quotient(lower, step).0.ceil();
        let cut = sum(product(units, step).0, offset).0;
        return cut.is_finite().then_some(cut);
    }

    let step = step as i64;
    let rhs = lower.ceil() as i64;
    let multiple = (-(-rhs).div_euclid(step) * step) as f64;
    let cut = multiple + offset;

    if offset.fract() == 0. && offset.abs() <= (1_u64 << 51) as f64 {
        Some(cut)
    } else {
        Some(cut.next_down())
    }
}

pub(super) fn bound(p: &Problem, vars: &Bounds, y: &[f64], step: Option<f64>) -> Option<f64> {
    let b = certificate::lower_bound(p, vars, y)?;

    if let Some(step) = step
        && (b - p.sense().sign() * p.offset()) % step != 0.
        && let Some(cut) = objective_cut(p, vars, y, step)
    {
        return Some(b.max(cut));
    }
    Some(b)
}

// For a row v*x >= rhs the box minimum switches endpoints at
// reduced[j]/v. At ties use the endpoint maximizing row activity.
// The first breakpoint with nonpositive right slope maximizes the
// piecewise linear dual along this direction.
fn line_search(
    vars: &Bounds,
    reduced: &[f64],
    row: impl Iterator<Item = (usize, f64)>,
    rhs: f64,
    breaks: &mut Vec<(f64, f64)>,
) -> Option<f64> {
    let mut deficit = rhs;

    breaks.clear();

    for (j, v) in row {
        if v == 0. {
            continue;
        }

        let (lo, hi) = (vars.lower()[j], vars.upper()[j]);
        let price = reduced[j] / v;

        if price > 0. && lo < hi {
            breaks.push((price, v.abs() * (hi - lo)));
        }
        let x = if (price > 0.) == (v > 0.) { lo } else { hi };
        deficit -= v * x;
    }
    if deficit <= 0. || !deficit.is_finite() {
        return None;
    }

    breaks.sort_unstable_by(|x, y| x.0.total_cmp(&y.0));

    for &(price, gain) in breaks.iter() {
        deficit -= gain;

        if deficit <= 0. {
            return price.is_finite().then_some(price);
        }
    }
    None
}

// Individual prices can stall when many rows share tight variables.
// Combine violated rows at a box minimizer, scaling each residual by
// the squared row norm so rescaling a constraint leaves its vote intact.
fn collective(
    p: &Problem,
    vars: &Bounds,
    costs: &[f64],
    prices: &mut [f64],
    stop: &impl Fn() -> bool,
) -> Option<()> {
    let b = p.row_bounds();

    let mut direction = vec![0.; costs.len()];
    let mut rhs = 0.;
    let mut count = 0;

    for (i, y) in prices.iter_mut().enumerate() {
        if i % 128 == 0 && stop() {
            return None;
        }
        let (js, vs) = p.constraints().row(i);
        let mut value = 0.;
        let mut norm = 0.;

        for (&j, &v) in js.iter().zip(vs) {
            let j = j as usize;
            let x = if costs[j] < 0. {
                vars.upper()[j]
            } else {
                vars.lower()[j]
            };
            value += v * x;
            norm += v * v;
        }

        let endpoint = value.clamp(b.lower()[i], b.upper()[i]);

        if !value.is_finite() || endpoint == value || norm == 0. {
            continue;
        }

        *y = (endpoint - value) / norm;
        rhs += *y * endpoint;
        count += 1;

        for (&j, &v) in js.iter().zip(vs) {
            direction[j as usize] += *y * v;
        }
    }

    if count < 2 || stop() {
        return None;
    }

    let scale = line_search(
        vars,
        costs,
        direction.into_iter().enumerate(),
        rhs,
        &mut Vec::new(),
    )?;

    for y in prices {
        *y *= scale;

        if !y.is_finite() {
            return None;
        }
    }
    Some(())
}

// If all costly integer columns vanish, zero flow can propagate through
// continuous links. A conflicting demand proves that some integer pays at
// least one unit of cost, even if the LP can open a fractional capacity.
pub(super) fn activation(
    p: &Problem,
    integers: &[usize],
    current: f64,
    iterations: &mut u64,
    limit: u64,
    stop: impl Fn() -> bool,
) -> Option<f64> {
    let sign = p.sense().sign();
    let a = p.constraints();

    if *iterations >= limit.saturating_sub(1)
        || p.offset() != 0.
        || p.num_vars() > 150_000
        || p.num_rows() > 150_000
        || a.nnz() > 750_000
        || stop()
        || p.var_bounds().lower().iter().any(|&v| v < 0.)
        || p.objective().iter().any(|&v| sign * v < 0.)
    {
        return None;
    }

    let cost = integers
        .iter()
        .map(|&j| sign * p.objective()[j])
        .filter(|&v| v > 0.)
        .reduce(f64::min)?;

    if cost <= current {
        return None;
    }

    // Each propagation sweep and demand pricing pass consumes one
    // iteration. Leave the final iteration for the node relaxation.
    let mut advance = || {
        if *iterations >= limit.saturating_sub(1) || stop() {
            return false;
        }

        *iterations += 1;
        true
    };

    let mut zero: Vec<_> = p.var_bounds().upper().iter().map(|&u| u == 0.).collect();

    for &j in integers {
        zero[j] |= p.objective()[j] != 0.;
    }

    let rows = p.row_bounds();

    // A work limit only weakens the proof. In a row with one sign left
    // and a zero endpoint, every nonzero term must vanish separately.
    for _ in 0..8 {
        if !advance() {
            return None;
        }

        let mut changed = false;

        for i in 0..p.num_rows() {
            if i % 128 == 0 && stop() {
                return None;
            }

            let (lo, hi) = (rows.lower()[i], rows.upper()[i]);

            if lo < 0. && hi > 0. {
                continue;
            }

            let (js, vs) = a.row(i);
            let mut positive = false;
            let mut negative = false;

            for (&j, &v) in js.iter().zip(vs) {
                if !zero[j as usize] {
                    positive |= v > 0.;
                    negative |= v < 0.;
                }
            }

            if (!positive && lo > 0.) || (!negative && hi < 0.) {
                return Some(if advance() {
                    add_demands(p, integers, cost, stop)
                } else {
                    cost
                });
            }

            if (!positive && lo == 0. && negative) || (!negative && hi == 0. && positive) {
                for (&j, &v) in js.iter().zip(vs) {
                    zero[j as usize] |= v != 0.;
                }

                changed = true;
            }
        }

        if !changed {
            break;
        }
    }
    None
}

// A positive demand d <= a'x needs at least d min(c_j/a_j) over
// positive coefficients, since x >= 0. Charge only continuous columns
// and reserve their support so neither the activation nor a later row
// spends the same cost again.
fn add_demands(p: &Problem, integers: &[usize], mut cost: f64, stop: impl Fn() -> bool) -> f64 {
    let mut used = vec![false; p.num_vars()];

    for &j in integers {
        used[j] = true;
    }

    let rows = p.row_bounds();

    for i in 0..p.num_rows() {
        if i % 128 == 0 && stop() {
            break;
        }
        let (sign, demand) = if rows.lower()[i] > 0. {
            (1., rows.lower()[i])
        } else if rows.upper()[i] < 0. {
            (-1., -rows.upper()[i])
        } else {
            continue;
        };

        let (js, vs) = p.constraints().row(i);
        let terms = js
            .iter()
            .zip(vs)
            .filter_map(|(&j, &v)| (sign * v > 0.).then_some((j as usize, sign * v)));

        let mut price = f64::INFINITY;

        for (j, v) in terms.clone() {
            if used[j] {
                price = 0.;
                break;
            }
            price = price.min((p.sense().sign() * p.objective()[j] / v).next_down());
        }

        if price.is_finite() && price > 0. {
            cost = cost.max(price.mul_add(demand, cost).next_down());

            for (j, _) in terms {
                used[j] = true;
            }
        }
    }

    cost
}

pub(super) fn trial(
    p: &Problem,
    vars: &Bounds,
    step: Option<f64>,
    stop: impl Fn() -> bool,
) -> Option<f64> {
    let a = p.constraints();

    if p.num_vars() < 128
        || p.num_vars() > 150_000
        || p.num_rows() > 150_000
        || a.nnz() > 750_000
        || stop()
    {
        return None;
    }
    let mut prices = vec![0.; p.num_rows()];
    let initial = certificate::lower_bound(p, vars, &prices);
    let mut reduced: Vec<_> = p.objective().iter().map(|c| p.sense().sign() * c).collect();
    let mut breaks = Vec::new();
    let rows = p.row_bounds();
    let mut changed = false;

    for (i, y) in prices.iter_mut().enumerate() {
        if i % 128 == 0 && stop() {
            break;
        }
        let (js, vs) = a.row(i);

        if js.is_empty() || js.len() > 4096 {
            continue;
        }

        for (sign, rhs) in [(1., rows.lower()[i]), (-1., -rows.upper()[i])] {
            if !rhs.is_finite() {
                continue;
            }

            let row = js.iter().zip(vs).map(|(&j, &a)| (j as usize, sign * a));

            if let Some(price) = line_search(vars, &reduced, row, rhs, &mut breaks) {
                *y = sign * price;

                for (&j, &coef) in js.iter().zip(vs) {
                    reduced[j as usize] -= *y * coef;
                }

                changed = true;
                break;
            }
        }
    }

    let coordinate = if changed && !stop() {
        bound(p, vars, &prices, step)
    } else {
        None
    };

    let best = initial.into_iter().chain(coordinate).reduce(f64::max);

    if stop() {
        return best;
    }

    prices.fill(0.);

    for (r, &c) in reduced.iter_mut().zip(p.objective()) {
        *r = p.sense().sign() * c;
    }

    let joint = collective(p, vars, &reduced, &mut prices, &stop)
        .filter(|_| !stop())
        .and_then(|_| bound(p, vars, &prices, step));

    best.into_iter().chain(joint).reduce(f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Csr;

    #[test]
    fn a_rounded_product_can_hide_a_negative_reduced_cost() {
        let cut = |a, price| {
            let p = Problem::minimize(
                vec![1.],
                Csr::from_triplets(1, 1, [(0, 0, a)]).unwrap(),
                Bounds::at_least(vec![1.]).unwrap(),
                Bounds::nonnegative(1),
            )
            .unwrap();

            objective_cut(&p, p.var_bounds(), &[price], 1.)
        };

        let a = 1_f64.next_up();
        let price = 1_f64.next_down();

        assert_eq!(a * price, 1.);
        assert!(a.mul_add(price, -1.) > 0.);
        assert_eq!(cut(a, price), None);
        assert_eq!(cut(1., a), None);
        assert_eq!(cut(1., 1.), Some(1.));
    }

    #[test]
    fn mandatory_integer_activation_crosses_continuous_links() {
        // Demand x >= 1, x <= y, and y <= 10 z. A stored zero in
        // the link must not disable the independent bypass w.
        for bypass in [0., 1.] {
            let a = Csr::from_raw_parts(
                3,
                4,
                vec![0, 2, 5, 7],
                vec![0, 3, 0, 1, 3, 1, 2],
                vec![-1., -bypass, -1., 1., 0., 1., -10.],
            )
            .unwrap();

            let p = Problem::maximize(
                vec![-0.1, 0., -7., 0.],
                a,
                Bounds::new(
                    vec![f64::NEG_INFINITY, 0., f64::NEG_INFINITY],
                    vec![-1., f64::INFINITY, 0.],
                )
                .unwrap(),
                Bounds::nonnegative(4),
            )
            .unwrap();
            let proof = activation(&p, &[2], 0., &mut 0, 10, || false);

            if bypass == 0. {
                assert!((7.09999..=7.1).contains(&proof.unwrap()));
            } else {
                assert_eq!(proof, None);
            }

            assert_eq!(activation(&p, &[], 0., &mut 0, 10, || false), None);
            assert_eq!(activation(&p, &[2], 0., &mut 0, 10, || true), None);
        }
    }

    #[test]
    fn disjoint_demands_do_not_charge_a_column_twice() {
        let a = Csr::from_triplets(4, 3, [(0, 0, 1.), (1, 0, 1.), (2, 1, 1.), (3, 2, 3.)]).unwrap();
        let p = Problem::minimize(
            vec![7., 2., 1.],
            a,
            Bounds::new(vec![1.; 4], vec![f64::INFINITY; 4]).unwrap(),
            Bounds::nonnegative(3),
        )
        .unwrap();

        // z >= 1 already contributes 7. Both copies of that demand must
        // be ignored. The remaining disjoint costs are 2 and 1/3.
        let mut used = 0;
        assert_eq!(activation(&p, &[0], 0., &mut used, 1, || false), None);
        assert_eq!(used, 0);
        assert_eq!(activation(&p, &[0], 0., &mut used, 2, || false), Some(7.));
        assert_eq!(used, 1);

        used = 0;
        let bound = activation(&p, &[0], 0., &mut used, 3, || false).unwrap();
        assert_eq!(used, 2);
        assert!((9.33333..=9. + 1. / 3.).contains(&bound));
    }

    #[test]
    fn shared_prices_recover_the_fractional_triangle_bound() {
        // A single greedy edge price blocks the two overlapping edges.
        // Half a unit per edge gives 3/2, rounded down to 1 for integers.
        let a = Csr::from_triplets(
            3,
            128,
            [
                (0, 0, 2.),
                (0, 1, 2.),
                (1, 1, 1.),
                (1, 2, 1.),
                (2, 2, -4.),
                (2, 0, -4.),
            ],
        )
        .unwrap();

        let mut c = vec![0.; 128];
        c[..3].fill(1.);
        let p = Problem::maximize(
            c,
            a,
            Bounds::new(
                vec![f64::NEG_INFINITY, f64::NEG_INFINITY, -4.],
                vec![2., 1., f64::INFINITY],
            )
            .unwrap(),
            Bounds::new(vec![0.; 128], vec![1.; 128]).unwrap(),
        )
        .unwrap();
        assert_eq!(trial(&p, p.var_bounds(), None, || false), Some(-1.5));
        assert_eq!(trial(&p, p.var_bounds(), Some(1.), || false), Some(-1.));
    }

    #[test]
    fn priced_rows_bound_both_objective_senses_with_signed_boxes() {
        let mut state = 11_u64;
        let mut draw = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((state >> 32) % 11) as f64 - 5.
        };

        let mut raised = 0;

        for k in 0..128 {
            let build = if k % 2 == 0 {
                Problem::minimize
            } else {
                Problem::maximize
            };

            let a = Csr::from_triplets(5, 128, (0..30).map(|i| (i / 6, i % 6, draw()))).unwrap();
            let mut costs = vec![0.; 128];

            for c in &mut costs[..6] {
                *c = draw();
            }

            let p = build(
                costs,
                a,
                Bounds::new(vec![-4.; 5], vec![5.; 5]).unwrap(),
                Bounds::new(vec![-1.; 128], vec![1.; 128]).unwrap(),
            )
            .unwrap()
            .with_offset(-2.)
            .unwrap();
            let vars = p.var_bounds();
            let lower = trial(&p, vars, None, || false).unwrap();
            let rounded = trial(&p, vars, Some(1.), || false).unwrap();
            assert!(rounded >= lower);
            let cheap = certificate::lower_bound(&p, vars, &[0.; 5]).unwrap();
            assert!(lower >= cheap);
            raised += usize::from(lower > cheap + 1e-8);
            let mut x = vec![0.; 128];

            for mut mask in 0..729 {
                for v in &mut x[..6] {
                    *v = (mask % 3) as f64 - 1.;
                    mask /= 3;
                }

                if (0..5).all(|i| (-4. ..=5.).contains(&p.constraints().row_dot(i, &x))) {
                    assert!(rounded <= p.sense().sign() * p.objective_value(&x) + 1e-9);
                }
            }
        }
        assert!(raised > 64);
    }
}
