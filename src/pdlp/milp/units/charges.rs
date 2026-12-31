//! A price on a balance can obscure the original pattern of zero costs.
//! Look for a sparse representative of the objective modulo equalities.
//! The choice of multiplier is heuristic. The substitution itself is exact.

use super::super::{
    reduce::exact,
    rounding::{product, sum, two_sum},
};
use super::{Problem, parts, quotient};

#[derive(Clone, Copy, Default)]
struct Column {
    degree: u32,
    integer: bool,
}

// A column in just one remaining equation nominates the multiplier
// that removes its price. Prefer a strict majority. Two disagreeing
// votes can come from opposite charges with one variable fixed to
// zero. Center the pair instead of choosing one orientation.
fn proposal(votes: &mut [f64], fixed: bool) -> f64 {
    if fixed && let [a, b] = votes {
        return *a * 0.5 + *b * 0.5;
    }
    let (_, mid, _) = votes.select_nth_unstable_by(votes.len() / 2, f64::total_cmp);
    let price = *mid;

    if votes.iter().filter(|&&v| v == price).count() > votes.len() / 2 {
        price
    } else {
        0.
    }
}

// Short significands are common in changes of units. Two 26-bit
// inputs can be multiplied without losing a significand bit. All
// operations still need an explicit exactness check.
fn compact(v: f64) -> bool {
    v.is_normal() && parts(v).0 < 1 << 26
}

fn update(old: f64, weight: f64, value: f64) -> Option<f64> {
    exact(sum(old, exact(product(weight, value))?))
}

fn equations(p: &Problem) -> impl Iterator<Item = usize> + '_ {
    let rows = p.row_bounds();
    (0..p.num_rows()).filter(|&i| rows.lower()[i] == rows.upper()[i])
}

// Look for a balance with a majority of compact nonzero costs before
// allocating incidence counts. Isolated prices alone give little
// evidence for a shared charge.
pub(in crate::pdlp::milp) fn shared_costs(p: &Problem) -> bool {
    let a = p.constraints();
    p.num_vars() <= 32768
        && p.num_rows() <= 32768
        && a.nnz() <= 262144
        && equations(p).any(|i| {
            let js = a.row(i).0;
            js.len() >= 2
                && js
                    .iter()
                    .filter(|&&j| compact(p.objective()[j as usize]))
                    .count()
                    > js.len() / 2
        })
}

pub(super) fn restore(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Problem> {
    if stop() || !shared_costs(p) {
        return None;
    }
    let a = p.constraints();
    let bounds = p.row_bounds();
    let vars = p.var_bounds();
    let priced = |prices: &[f64]| prices.iter().filter(|&&v| v != 0.).count();

    let mut col = vec![Column::default(); p.num_vars()];

    for &j in ids {
        col[j].integer = true;
    }

    let mut rows = Vec::with_capacity(equations(p).count());

    for i in equations(p) {
        let js = a.row(i).0;

        // A singleton equation can price the endpoint of a chain.
        // Count it so that endpoint cannot vote on the adjacent link.
        if js.is_empty() {
            continue;
        }

        rows.push(i);

        for &j in js {
            col[j as usize].degree += 1;
        }
    }

    let mut cost = p.objective().to_vec();
    let mut offset = p.offset();
    let mut tail = 0.;
    let mut votes = Vec::new();
    let mut left = 1_048_576usize;

    // Unpriced switches can leave costs on continuous flows. Give
    // integer leaves the first opportunity to reveal that pattern.
    for integers in [true, false] {
        while !rows.is_empty() {
            if stop() {
                return None;
            }

            let mut first = 0;
            let mut anchor = (0, 0);
            let mut progress = false;

            for processed in 0..rows.len() {
                let row = rows[first];
                let (js, coeff) = a.row(row);
                left = left.checked_sub(js.len())?;

                if processed.is_multiple_of(256) && stop() {
                    return None;
                }

                votes.clear();

                let mut fixed = false;
                let mut pairs = 0;

                for (&j, &value) in js.iter().zip(coeff) {
                    let j = j as usize;

                    if integers && !col[j].integer {
                        continue;
                    }
                    if col[j].degree == 2 {
                        pairs += 1;
                    }
                    if col[j].degree != 1
                        || (vars.lower()[j].is_infinite() && vars.upper()[j].is_infinite())
                    {
                        continue;
                    }

                    // Ignore fine residuals that would spread long
                    // significands to the rest of the equality.
                    let q = quotient(cost[j], value)
                        .filter(|&v| compact(v))
                        .unwrap_or(0.);
                    votes.push(q);
                    fixed |= vars.lower()[j] == 0. && vars.upper()[j] == 0.;
                }

                if votes.is_empty() {
                    if pairs > anchor.0 {
                        anchor = (pairs, first);
                    }

                    first += 1;
                    continue;
                }

                let choice = proposal(&mut votes, fixed);

                if choice != 0. {
                    // Intermediate offsets can need one more bit
                    // until opposite charges cancel. Require exact
                    // products, exact tail additions and an exact
                    // final sum before accepting the new objective.
                    let term = exact(product(choice, bounds.lower()[row]))?;
                    let (next, loss) = two_sum(offset, term);
                    tail = exact(sum(tail, loss))?;
                    offset = next;
                }
                for (&j, &value) in js.iter().zip(coeff) {
                    let j = j as usize;
                    col[j].degree -= 1;

                    if choice != 0. {
                        cost[j] = update(cost[j], -choice, value)?;
                    }
                }

                rows.swap_remove(first);
                progress = true;
            }

            if !progress {
                // In a closed network only potential differences
                // matter. Set one price to zero where this exposes
                // the most new leaves. It is safe to do so even
                // outside networks since no coefficient changes.
                if integers || anchor.0 == 0 {
                    break;
                }

                for &j in a.row(rows.swap_remove(anchor.1)).0 {
                    col[j as usize].degree -= 1;
                }
            }
        }
    }

    if priced(&cost) >= priced(p.objective()) || stop() {
        return None;
    }
    let mut q = p.clone().with_offset(exact(sum(offset, tail))?).ok()?;
    q.set_objective(cost).ok()?;
    Some(q)
}

// An exact substitution changes the price of an approximate point by the
// weighted equality residuals. If that would put the point below its lower
// bound, try one tiny step in a continuous variable retained in both costs.
// Never change the bound. Postsolve checks every original row, the actual
// price, and its distances to the previous price and bound.
pub(super) fn reconcile(
    p: &Problem,
    sparse: &Problem,
    x: &mut [f64],
    cost: &mut f64,
    tolerance: f64,
) {
    use super::super::point_objective;

    let original = point_objective(p, x);
    let delta = *cost - original;
    let tol = tolerance.min(1e-8);
    let limit = tol * cost.abs().max(1.);

    if delta == 0. || !delta.is_finite() || delta.abs() > limit {
        return;
    }

    let sign = p.sense().sign();

    if sign * delta < 0. {
        *cost = original;
        return;
    }

    // Integer coordinates have already been rounded. Prefer a large
    // price so the correction moves the quantity as little as possible.
    let vars = p.var_bounds();
    let c = p.objective();
    let best = (0..x.len())
        .filter(|&j| {
            if x[j].fract() == 0.
                || c[j] == 0.
                || sparse.objective()[j] == 0.
                || c[j].is_sign_positive() != sparse.objective()[j].is_sign_positive()
            {
                return false;
            }
            let next = x[j] + delta / c[j];
            (next - x[j]).abs() <= tol * x[j].abs().max(1.)
                && next >= vars.lower()[j]
                && next <= vars.upper()[j]
        })
        .max_by(|&j, &k| c[j].abs().total_cmp(&c[k].abs()));
    let Some(j) = best else {
        return;
    };
    let prior = x[j];
    let mut next = prior + delta / c[j];

    for _ in 0..2 {
        if next < vars.lower()[j]
            || next > vars.upper()[j]
            || (next - prior).abs() > tol * prior.abs().max(1.)
        {
            break;
        }
        x[j] = next;
        let actual = point_objective(p, x);
        let gap = sign * (actual - *cost);

        if (0. ..=limit).contains(&gap) {
            *cost = actual;
            return;
        }

        next = if sign * c[j] > 0. {
            next.next_up()
        } else {
            next.next_down()
        };
    }

    x[j] = prior;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn signed_roundoff_is_reconciled_without_touching_discrete_quantities() {
        for minimize in [true, false] {
            for sign in [1., -1.] {
                let sense = if minimize {
                    Problem::minimize
                } else {
                    Problem::maximize
                };

                let p = sense(
                    vec![1., 1., sign],
                    Csr::from_triplets(1, 3, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
                    Bounds::equal_to(vec![1.]).unwrap(),
                    Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
                )
                .unwrap()
                .with_offset(-1.)
                .unwrap();
                let q = restore(&p, &[0], || false).unwrap();

                for drift in [-1e-13, 1e-13] {
                    let mut x = vec![0., 1. + drift, 0.5];
                    let mut price = sign * 0.5;
                    reconcile(&p, &q, &mut x, &mut price, 1e-8);
                    let point = super::super::super::candidate(&p, x, &[0], 1e-8).unwrap();
                    assert_eq!(point.x[0], 0.);
                    assert_eq!(point.x[1], 1. + drift);
                    assert_eq!(price, point.objective);
                    assert!((0. ..=2e-13).contains(&(p.sense().sign() * (price - sign * 0.5))));
                }

                let mut x = [0., 0.9, 0.5];
                let mut price = sign * 0.5;
                reconcile(&p, &q, &mut x, &mut price, 1e-8);
                assert_eq!(x, [0., 0.9, 0.5]);
                assert_eq!(price, sign * 0.5);
            }
        }
    }

    #[test]
    fn no_step_can_leave_the_box_or_move_an_integer() {
        let p = chain(-1.5);
        let q = restore(&p, &[0, 1], || false).unwrap();
        let mut x = [1., 0., 0., 0.5 - 1e-13, 1.];
        let mut price = 5.;
        reconcile(&p, &q, &mut x, &mut price, 1e-8);
        assert_eq!(x, [1., 0., 0., 0.5 - 1e-13, 1.]);
        assert_eq!(price, 5.);
    }

    #[test]
    fn zero_price_slack_keeps_its_balance_until_the_cost_is_recovered() {
        // Two shortages cost one per unit. Subtracting the first balance
        // and adding twice the second cancels one shortage price.
        let p = Problem::minimize(
            vec![4., 2., 1., 0., -2., 3., 1.],
            Csr::from_triplets(
                2,
                7,
                [
                    (0, 0, 2.),
                    (0, 1, 2.),
                    (0, 2, 7.),
                    (0, 3, 1.),
                    (0, 4, 1.),
                    (1, 0, 3.),
                    (1, 1, 2.),
                    (1, 2, 4.),
                    (1, 5, 1.),
                    (1, 6, 1.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![7., 5.]).unwrap(),
            Bounds::new(
                vec![0.; 7],
                vec![1., 1., 1., f64::INFINITY, 0., f64::INFINITY, 0.],
            )
            .unwrap(),
        )
        .unwrap()
        .with_offset(-3.)
        .unwrap();

        let ids = [0, 1, 2];
        assert!(super::super::reduce::project(&p, &ids, || false).is_some());
        let q = restore(&p, &ids, || false).unwrap();
        assert_eq!(q.objective(), &[0., 0., 0., 1., -1., 1., -1.]);
        assert_eq!(q.offset(), 0.);
        let answer = crate::solve_milp(&p, &ids, crate::Settings::default(), 1).unwrap();
        assert_eq!(answer.status, crate::MilpStatus::Optimal);
        assert_eq!(answer.best_bound, Some(1.));
        assert_eq!(answer.incumbent.unwrap().objective, 1.);
        assert_eq!(answer.nodes, 0);
    }

    fn chain(offset: f64) -> Problem {
        Problem::minimize(
            vec![-0.5, -0.5, 1.5, 4., 5.],
            Csr::from_triplets(
                2,
                5,
                [(0, 0, 1.), (0, 1, 1.), (0, 2, 1.), (1, 2, 1.), (1, 3, 2.)],
            )
            .unwrap(),
            Bounds::equal_to(vec![1., 1.]).unwrap(),
            Bounds::new(vec![0.; 5], vec![1.; 5]).unwrap(),
        )
        .unwrap()
        .with_offset(offset)
        .unwrap()
    }

    #[test]
    fn integer_leaves_expose_exact_flow_prices_with_an_offset() {
        let p = chain(-1.5);
        let q = restore(&p, &[0, 1], || false).unwrap();
        assert_eq!(q.objective(), &[0., 0., 0., 0., 5.]);
        assert_eq!(q.offset(), 0.);

        for mut x in [
            [1., 0., 0., 0.5, 0.],
            [0., 1., 0., 0.5, 0.],
            [0., 0., 1., 0., 0.],
        ] {
            for y in [0., 0.25, 1.] {
                x[4] = y;
                assert_eq!(q.objective_value(&x), p.objective_value(&x));
            }
        }

        assert!(restore(&q, &[0, 1], || false).is_none());
    }

    #[test]
    fn an_endpoint_fixed_by_an_equation_does_not_vote_on_its_neighbor() {
        let p = Problem::minimize(
            vec![7., -3., 1.],
            Csr::from_triplets(2, 3, [(0, 0, -1.), (0, 1, 1.), (1, 0, 1.)]).unwrap(),
            Bounds::equal_to(vec![1., 1.]).unwrap(),
            Bounds::new(vec![0.; 3], vec![4.; 3]).unwrap(),
        )
        .unwrap()
        .with_offset(-1.)
        .unwrap();
        let q = restore(&p, &[2], || false).unwrap();
        assert_eq!(q.objective(), &[0., 0., 1.]);
        assert_eq!(q.offset(), 0.);

        for y in 0..=4 {
            assert_eq!(
                q.objective_value(&[1., 2., y as f64]),
                p.objective_value(&[1., 2., y as f64])
            );
        }
    }

    #[test]
    fn a_cycle_needs_only_price_differences() {
        let p = Problem::maximize(
            vec![3., -5., 2., -7.],
            Csr::from_triplets(
                3,
                4,
                [
                    (0, 0, 1.),
                    (0, 2, -1.),
                    (1, 0, -1.),
                    (1, 1, 1.),
                    (2, 1, -1.),
                    (2, 2, 1.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![0.; 3]).unwrap(),
            Bounds::new(vec![0.; 4], vec![1.; 4]).unwrap(),
        )
        .unwrap()
        .with_offset(9.)
        .unwrap();
        let q = restore(&p, &[2, 0, 1], || false).unwrap();
        assert_eq!(q.objective(), &[0., 0., 0., -7.]);

        for x in [[1., 1., 1., 0.], [0., 0., 0., 1.]] {
            assert_eq!(q.objective_value(&x), p.objective_value(&x));
        }
    }

    #[test]
    fn opposite_charges_can_restore_the_lost_low_bit_of_an_offset() {
        let large = (1_u64 << 53) as f64;
        let instance = |b| {
            Problem::minimize(
                vec![1.; 4],
                Csr::from_triplets(2, 4, [(0, 0, 1.), (0, 1, 1.), (1, 2, 1.), (1, 3, 1.)]).unwrap(),
                Bounds::equal_to(vec![1., b]).unwrap(),
                Bounds::new(vec![-large; 4], vec![large; 4]).unwrap(),
            )
            .unwrap()
            .with_offset(large)
            .unwrap()
        };
        let q = restore(&instance(-large), &[0, 1, 2, 3], || false).unwrap();
        assert_eq!(q.objective(), &[0.; 4]);
        assert_eq!(q.offset(), 1.);
        assert!(restore(&instance(0.), &[0, 1, 2, 3], || false).is_none());
    }

    #[test]
    fn interruption_and_loss_of_a_single_bit_leave_the_model_unchanged() {
        let p = chain((1_u64 << 54) as f64);
        assert!(restore(&p, &[0, 1], || false).is_none());
        assert_eq!(p.objective(), &[-0.5, -0.5, 1.5, 4., 5.]);
        assert!(restore(&chain(0.), &[0, 1], || true).is_none());
        assert!(update(1., 1., f64::EPSILON / 2.).is_none());
        assert!(update(0., 3., 1_f64.next_up()).is_none());
        assert!(update(0., 0.5, f64::from_bits(1)).is_none());
    }

    #[test]
    fn skip_inequalities_and_ambiguous_prices() {
        let p = chain(0.);
        let q = p
            .with_linear_rows(
                p.constraints().clone(),
                Bounds::at_most(vec![1., 1.]).unwrap(),
            )
            .unwrap();
        assert!(restore(&q, &[0, 1], || false).is_none());
        assert_eq!(proposal(&mut [3., 7.], false), 0.);
        assert_eq!(proposal(&mut [3., 7.], true), 5.);
        assert_eq!(proposal(&mut [3., 7., 3.], false), 3.);
    }
}
