//! Row prices for finished and interrupted relaxations.
//! Check price bounds by independent box minimization. A separate
//! activation proof propagates zeros before pricing disjoint demands.

use super::super::simplex::PriceDirection;
use super::{Bounds, Problem, certificate};

// Normalize to minimization. A wrong-sign price on a one-sided row
// would give an infinite endpoint in the independent box minimum.
pub(super) fn project(p: &Problem, prices: &mut [f64]) {
    let sign = p.sense().sign();

    for (i, y) in prices.iter_mut().enumerate() {
        *y = finite_side(p.row_bounds(), i, sign * *y);
    }
}

fn finite_side(rows: &Bounds, i: usize, y: f64) -> f64 {
    if (y > 0. && !rows.lower()[i].is_finite()) || (y < 0. && !rows.upper()[i].is_finite()) {
        0.
    } else {
        y
    }
}

// The cheapest completion of an integer assignment lies on the cost grid.
// The box minimum rounds once to nearest. Its predecessor is a lower
// enclosure, even when adding the offset rounded the minimum upwards.
// Round down through every operation around the integer ceiling.
pub(super) fn objective_cut(bound: f64, offset: f64, step: f64) -> f64 {
    use super::rounding::{product, quotient, sum};

    let lower = sum(bound.next_down(), -offset).0;
    let units = quotient(lower, step).0.ceil();
    let cut = sum(product(units, step).0, offset).0;

    if cut.is_finite() {
        bound.max(cut)
    } else {
        bound
    }
}

pub(super) struct Split {
    pub gap: f64,
    pub last_node: bool,
    pub step: Option<f64>,
}

impl Split {
    // Check both sides using the same independent box minimum as a
    // completed LP. The child intervals cover every integer solution
    // at this node. Restore the parent before returning to the tree.
    pub(super) fn price(
        self,
        p: &mut Problem,
        y: &[f64],
        (j, left, right, value): (usize, f64, f64, f64),
        mut state: PriceDirection<'_>,
        iterations: &mut u64,
        stop: impl Fn() -> bool,
    ) -> [f64; 2] {
        let (lo, hi) = (p.var_bounds().lower()[j], p.var_bounds().upper()[j]);
        let mut bounds = [f64::NEG_INFINITY; 2];

        for (i, limit) in state.limits.into_iter().enumerate() {
            if stop() {
                break;
            }

            let (l, h, dir, dist) = if i == 0 {
                (lo, hi.min(left), 1., value - left)
            } else {
                (lo.max(right), hi, -1., right - value)
            };

            if l > h || dist <= 0. || limit <= 0. {
                continue;
            }

            // With no finite breakpoint, try a step large enough to
            // cover the gap. A bad estimate can only lose an opportunity.
            let gap = self.gap;
            let alpha = if limit.is_finite() {
                limit
            } else if gap.is_finite() {
                (gap / dist).max(1.) * 2.
            } else {
                1.
            };

            // Otherwise a child LP can do its own pricing. Only pay
            // for a separate box minimum if this side could close.
            if !alpha.is_finite()
                || (!self.last_node && alpha * dist + self.step.unwrap_or(0.) < gap)
            {
                continue;
            }

            *iterations += 1;

            for (k, v) in state.shifted.iter_mut().enumerate() {
                *v = finite_side(
                    p.row_bounds(),
                    k,
                    (dir * alpha).mul_add(state.direction[k], y[k]),
                );
            }

            if p.set_var_interval(j, l, h).is_none() {
                continue;
            }
            let bound = state.work.lower_bound(p, p.var_bounds(), state.shifted);
            p.set_var_interval(j, lo, hi)
                .expect("restore original bounds");

            if let Some(b) = bound {
                bounds[i] = rounded(p, b, self.step);
            }
        }

        bounds
    }
}

fn rounded(p: &Problem, b: f64, step: Option<f64>) -> f64 {
    step.map_or(b, |s| objective_cut(b, p.sense().sign() * p.offset(), s))
}

// With zero row prices the reduced costs are just signed costs.
// Ignore free, unpriced columns and round the whole minimum once.
pub(super) fn unpriced(p: &Problem, vars: &Bounds) -> Option<f64> {
    let sign = p.sense().sign();
    let terms = p
        .objective()
        .iter()
        .enumerate()
        .filter(|&(_, &c)| c != 0.)
        .map(|(j, &c)| {
            let cost = sign * c;
            [
                cost,
                if cost > 0. {
                    vars.lower()[j]
                } else {
                    vars.upper()[j]
                },
            ]
        })
        .chain([[sign * p.offset(), 1.]]);

    if terms.clone().any(|[_, v]| !v.is_finite()) {
        return None;
    }
    let lower = super::rounding::rounded_pairs(terms);
    lower.is_finite().then_some(lower)
}

pub(super) fn bound(p: &Problem, vars: &Bounds, y: &[f64], step: Option<f64>) -> Option<f64> {
    bound_with(None, p, vars, y, step)
}

pub(super) fn bound_with(
    work: Option<certificate::BoxPrices<'_>>,
    p: &Problem,
    vars: &Bounds,
    y: &[f64],
    step: Option<f64>,
) -> Option<f64> {
    let b = match work {
        Some(mut prices) => prices.lower_bound(p, vars, y),
        None => certificate::lower_bound(p, vars, y),
    }?;
    Some(rounded(p, b, step))
}

// For a row v*x >= rhs the box minimum switches endpoints at
// reduced[j]/v. At ties use the endpoint maximizing row activity.
// The first breakpoint with nonpositive right slope maximizes the
// piecewise linear dual along this direction.
pub(super) fn line_search(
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
    let initial = unpriced(p, vars);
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
    fn opposite_price_steps_bound_both_children_and_restore_the_parent() {
        use crate::{Settings, Solver, pdlp::Backend};

        // min 3s + 2t subject to 2x + s - t = 5, x integral.
        // The relaxation costs zero at x=2.5. Moving to x=2 or
        // x=3 requires one unit of the corresponding slack.
        for scale in [1., -16., 0.125] {
            for sign in [1., -1.] {
                let make = if sign > 0. {
                    Problem::minimize
                } else {
                    Problem::maximize
                };

                let p = make(
                    vec![0., 3. * sign, 2. * sign],
                    Csr::from_triplets(1, 3, [(0, 0, 2. * scale), (0, 1, scale), (0, 2, -scale)])
                        .unwrap(),
                    Bounds::equal_to(vec![5. * scale]).unwrap(),
                    Bounds::new(vec![0.; 3], vec![5., f64::INFINITY, f64::INFINITY]).unwrap(),
                )
                .unwrap()
                .with_offset(-sign)
                .unwrap();
                let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();

                for cancel in [false, true] {
                    let mut lp = solver.solve();
                    assert_eq!(lp.x, [2.5, 0., 0.]);
                    project(&p, &mut lp.y);
                    let Backend::Simplex(simplex) = &mut solver.backend else {
                        unreachable!()
                    };
                    let direction = simplex.price_direction(&p, &lp.y, 0).unwrap();
                    let calls = std::cell::Cell::new(0);
                    let mut iterations = 0;
                    let values = Split {
                        gap: f64::INFINITY,
                        last_node: true,
                        step: None,
                    }
                    .price(
                        &mut solver.problem,
                        &lp.y,
                        (0, 2., 3., 2.5),
                        direction,
                        &mut iterations,
                        || {
                            calls.set(calls.get() + 1);
                            cancel && calls.get() == 2
                        },
                    );
                    assert_eq!(values, [2., if cancel { f64::NEG_INFINITY } else { 1. }]);
                    assert_eq!(iterations, if cancel { 1 } else { 2 });
                    assert_eq!(solver.problem.var_bounds().lower(), p.var_bounds().lower());
                    assert_eq!(solver.problem.var_bounds().upper(), p.var_bounds().upper());
                }
            }
        }
    }

    #[test]
    fn zero_prices_match_the_box_certificate_in_both_senses() {
        let inf = f64::INFINITY;
        let large = 2f64.powi(54);

        for sign in [1., -1.] {
            let make = if sign > 0. {
                Problem::minimize
            } else {
                Problem::maximize
            };

            let p = make(
                vec![sign * large, -0.25 * sign, 0., 0.125 * sign],
                Csr::from_triplets(1, 4, [(0, 1, 1.), (0, 2, 1.)]).unwrap(),
                Bounds::at_least(vec![0.]).unwrap(),
                Bounds::new(vec![1., -inf, -inf, -1.], vec![inf, 2., inf, 3.]).unwrap(),
            )
            .unwrap()
            .with_offset(-sign * large)
            .unwrap();
            let vars = p.var_bounds();
            let lower = unpriced(&p, vars);
            assert_eq!(lower, Some(-0.625));
            assert_eq!(lower, certificate::lower_bound(&p, vars, &[0.]));
            let open = Bounds::new(vec![1., -inf, -inf, -1.], vec![inf; 4]).unwrap();
            assert_eq!(unpriced(&p, &open), None);
        }
    }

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

            bound(&p, p.var_bounds(), &[price], Some(1.))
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
    fn rounded_prices_cannot_skip_an_attainable_objective() {
        for step in [2_f64.powi(-20), 0.125, 1., 1.25, 3., 1_000_000.] {
            for offset in [-1e20, -0.1, 0., 0.1, 1.5 * f64::EPSILON, 1e20] {
                for k in -32..=32 {
                    let cost = f64::from(k) * step + offset;
                    assert_eq!(objective_cut(cost, offset, step), cost);

                    let lower = cost.next_down();
                    let cut = objective_cut(lower, offset, step);
                    assert!((lower..=cost).contains(&cut));
                }
            }
        }

        assert_eq!(objective_cut(3.75, 0.5, 1.25), 4.25);
        assert_eq!(objective_cut(-3.75, -0.5, 1.25), -3.);
        assert_eq!(objective_cut(-f64::MAX, 0., 1.), -f64::MAX);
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
