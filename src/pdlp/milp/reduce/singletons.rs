//! Recover direct costs and inequalities from auxiliary continuous
//! variables that occur only once. Eliminate at most one per equality
//! so the removed coordinates are independent during reconstruction.

use super::{Bounds, Csr, Problem, Reduced, Sense, exact, product, quotient, sum};
use crate::scalar::Dot;

pub(super) struct Singleton {
    row: usize,
    column: usize,
    coefficient: f64,
}

impl Singleton {
    pub(super) fn restore(self, p: &Problem, x: &mut [f64], cost: Option<&mut f64>) {
        let mut residual = Dot::default();
        residual.accumulate(p.row_bounds().lower()[self.row], 1.);
        let (cols, values) = p.constraints().row(self.row);

        for (&j, &a) in cols.iter().zip(values) {
            if j as usize != self.column {
                residual.accumulate(-a, x[j as usize]);
            }
        }
        let mut value = residual.value() / self.coefficient;
        // A priced singleton is free and the only objective term.
        // Rounding its definition before adding the offset can change
        // the rounded cost. Prefer the exact target. If consecutive
        // coordinates straddle it, only the conservative endpoint can
        // stand in for the primal cost. The dual bound stays unchanged.
        let price = p.objective()[self.column];

        if price != 0.
            && value.is_finite()
            && let Some(target) = cost
        {
            let actual = price.mul_add(value, p.offset());

            if actual != *target && actual.is_finite() {
                let other = if (actual < *target) == (price > 0.) {
                    value.next_up()
                } else {
                    value.next_down()
                };

                let alternate = price.mul_add(other, p.offset());

                if alternate == *target {
                    value = other;
                } else if alternate.is_finite() && (actual < *target) != (alternate < *target) {
                    if p.sense().sign() * actual < p.sense().sign() * *target {
                        value = other;
                        *target = alternate;
                    } else {
                        *target = actual;
                    }
                }
            }
        }
        x[self.column] = if value.is_finite() {
            value.max(p.var_bounds().lower()[self.column])
        } else {
            value
        };
    }
}

// Only a free column can absorb either sign without adding another
// restriction. A single objective term also avoids cancellation with
// existing prices when substituting its definition.
pub(in crate::pdlp::milp) fn total_column(p: &Problem) -> Option<usize> {
    let mut priced = p.objective().iter().enumerate().filter(|(_, c)| **c != 0.);
    let (j, _) = priced.next()?;
    let bounds = p.var_bounds();
    (bounds.lower()[j] == f64::NEG_INFINITY
        && bounds.upper()[j] == f64::INFINITY
        && priced.next().is_none())
    .then_some(j)
}

// a*x + v*z = b, so c*z = (c/v)*b - (c/v)*a*x.
pub(super) fn direct_cost(p: &Problem, column: usize, v: f64, b: f64) -> Option<(f64, f64)> {
    let ratio = exact(quotient(p.objective()[column], v))?;
    let offset = exact(sum(p.offset(), exact(product(ratio, b))?))?;
    Some((ratio, offset))
}

pub(in crate::pdlp::milp) fn project(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Reduced> {
    let n = p.num_vars();
    let m = p.num_rows();
    let rows = p.row_bounds();
    let vars = p.var_bounds();
    let unpriced = |j: usize| {
        p.objective()[j] == 0. && vars.lower()[j] == 0. && vars.upper()[j] == f64::INFINITY
    };

    let total = total_column(p);

    if ids.len() >= n
        || (total.is_none() && !(0..n).any(unpriced))
        || !(0..m).any(|i| rows.lower()[i] == rows.upper()[i])
    {
        return None;
    }

    // Reuse the column counts as the old-to-new index map.
    let a = p.constraints();

    let mut index = vec![0u32; n];

    for block in a.col_idx().chunks(4096) {
        if stop() {
            return None;
        }

        for &j in block {
            let count = &mut index[j as usize];
            *count = (*count + 1).min(2);
        }
    }

    for &j in ids {
        index[j] = 0;
    }

    let mut singletons = Vec::new();
    let mut definition = None;

    for i in 0..m {
        if rows.lower()[i] != rows.upper()[i] {
            continue;
        }
        let (cols, values) = a.row(i);

        let mut slack = None;

        for (&j, &v) in cols.iter().zip(values) {
            let j = j as usize;

            if index[j] != 1 || v == 0. {
                continue;
            }

            if total == Some(j) {
                definition = Some(i);
                slack = Some((j, v));
                break;
            }
            if slack.is_none() && unpriced(j) {
                slack = Some((j, v));

                if total.is_none() {
                    break;
                }
            }
        }
        if let Some((column, coefficient)) = slack {
            index[column] = u32::MAX;
            singletons.push(Singleton {
                row: i,
                column,
                coefficient,
            });
        }
    }
    if singletons.is_empty() || stop() {
        return None;
    }

    let mut columns = Vec::with_capacity(n - singletons.len());

    for (j, slot) in index.iter_mut().enumerate() {
        if *slot != u32::MAX {
            *slot = columns.len() as u32;
            columns.push(j);
        }
    }

    let mut lower = rows.lower().to_vec();
    let mut upper = rows.upper().to_vec();

    let pick = |v: &[f64]| columns.iter().map(|&j| v[j]).collect::<Vec<_>>();
    let mut objective = pick(p.objective());
    let mut offset = p.offset();
    let mut nnz = a.nnz() - singletons.len();

    for pivot in &singletons {
        if Some(pivot.row) == definition {
            let (ratio, constant) =
                direct_cost(p, pivot.column, pivot.coefficient, lower[pivot.row])?;
            offset = constant;
            let (cols, values) = a.row(pivot.row);
            nnz -= cols.len() - 1;

            for (&j, &value) in cols.iter().zip(values) {
                let k = index[j as usize];

                if k != u32::MAX {
                    let cost = &mut objective[k as usize];
                    *cost = exact(sum(*cost, exact(product(-ratio, value))?))?;
                }
            }
        } else if pivot.coefficient > 0. {
            lower[pivot.row] = f64::NEG_INFINITY;
        } else {
            upper[pivot.row] = f64::INFINITY;
        }
    }

    if let Some(i) = definition {
        lower.remove(i);
        upper.remove(i);
    }
    let row_count = lower.len();
    let mut ptr = Vec::with_capacity(row_count + 1);
    let mut cols = Vec::with_capacity(nnz);
    let mut values = Vec::with_capacity(nnz);

    ptr.push(0);

    for i in 0..m {
        if i % 128 == 0 && stop() {
            return None;
        }
        if definition == Some(i) {
            continue;
        }
        let (js, vs) = a.row(i);

        for (&j, &v) in js.iter().zip(vs) {
            let k = index[j as usize];

            if k != u32::MAX {
                cols.push(k);
                values.push(v);
            }
        }
        ptr.push(cols.len() as u32);
    }

    let build = match p.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };

    let problem = build(
        objective,
        Csr::from_raw_parts(row_count, columns.len(), ptr, cols, values).ok()?,
        Bounds::new(lower, upper).ok()?,
        Bounds::new(pick(vars.lower()), pick(vars.upper())).ok()?,
    )
    .ok()?
    .with_offset(offset)
    .ok()?;

    Some(Reduced {
        problem,
        integers: ids.iter().map(|&j| index[j] as usize).collect(),
        columns,
        values: vec![0.; n],
        copies: Vec::new(),
        singletons,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{MilpStatus, Settings, solve_milp};

    #[test]
    fn both_sides_survive_column_mapping_and_exact_cost_checks() {
        let p = Problem::maximize(
            vec![0., 3., 0., 1.],
            Csr::from_triplets(
                2,
                4,
                [
                    (0, 0, 3.),
                    (0, 1, 2.),
                    (0, 3, 1.),
                    (1, 1, 1.),
                    (1, 2, -7.),
                    (1, 3, 2.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![5., 1.]).unwrap(),
            Bounds::new(vec![0.; 4], vec![f64::INFINITY, 3., f64::INFINITY, 3.]).unwrap(),
        )
        .unwrap()
        .with_offset(-2.)
        .unwrap();
        let r = project(&p, &[3, 1], || false).unwrap();
        assert_eq!(r.columns, [1, 3]);
        assert_eq!(r.integers, [1, 0]);
        assert_eq!(r.problem.row_bounds().lower(), &[f64::NEG_INFINITY, 1.]);
        assert_eq!(r.problem.row_bounds().upper(), &[5., f64::INFINITY]);
        assert_eq!(r.expand(&p, vec![2., 0.]), [1. / 3., 2., 1. / 7., 0.]);
        assert!(project(&p, &[1, 3], || true).is_none());
        let mut mixed = p.clone();
        let bounds = Bounds::new(vec![5., 1.], vec![5., f64::INFINITY]).unwrap();
        mixed.set_row_bounds(bounds).unwrap();
        let partial = project(&mixed, &[1, 3], || false).unwrap();
        assert_eq!(partial.columns, [1, 2, 3]);
        assert_eq!(
            partial.problem.row_bounds().lower(),
            &[f64::NEG_INFINITY, 1.]
        );
        assert_eq!(partial.problem.row_bounds().upper(), &[5., f64::INFINITY]);
        assert!(project(&partial.problem, &partial.integers, || false).is_none());
        let answer = solve_milp(&p, &[3, 1], Settings::default(), 64).unwrap();
        assert_eq!(answer.status, MilpStatus::Optimal);
        let point = answer.incumbent.unwrap();
        assert_eq!(point.objective, 5.);
        assert_eq!(point.x, [0., 2., 3. / 7., 1.]);
    }

    #[test]
    fn projected_optima_match_direct_enumeration_with_signed_slacks() {
        let mut state = 851043_u64;
        let mut sample = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((state >> 32) % 13) as f64 - 6.
        };

        let ids = [1, 3, 4, 6];

        for trial in 0..96 {
            let mut costs = vec![0.; 7];
            let mut upper = vec![f64::INFINITY; 7];

            for j in ids {
                costs[j] = sample();
                upper[j] = 1.;
            }

            let mut entries = Vec::new();
            let mut rhs = Vec::new();
            let mut signs = Vec::new();

            for (i, column) in [0, 2, 5].into_iter().enumerate() {
                let sign = if trial & (1 << i) == 0 { 1. } else { -1. };
                signs.push(sign);
                entries.push((i, column, sign * [3., 7., 0.5][i]));

                for j in ids {
                    entries.push((i, j, sample()));
                }

                rhs.push(sample());
            }

            let p = Problem::minimize(
                costs,
                Csr::from_triplets(3, 7, entries).unwrap(),
                Bounds::equal_to(rhs.clone()).unwrap(),
                Bounds::new(vec![0.; 7], upper).unwrap(),
            )
            .unwrap()
            .with_offset(-2.)
            .unwrap();

            let mut best = f64::INFINITY;

            for assignment in 0..16 {
                let mut x = [0.; 7];

                for (i, j) in ids.into_iter().enumerate() {
                    x[j] = f64::from(assignment & (1 << i) != 0);
                }

                if (0..3).all(|i| signs[i] * (rhs[i] - p.constraints().row_dot(i, &x)) >= 0.) {
                    best = best.min(p.objective_value(&x));
                }
            }

            let answer = solve_milp(&p, &ids, Settings::default(), 512).unwrap();

            if best.is_finite() {
                assert_eq!(answer.status, MilpStatus::Optimal, "trial {trial}");
                let point = answer.incumbent.unwrap();
                assert_eq!(point.objective, best);
                assert!(point.violation <= 1e-8);
            } else {
                assert_eq!(answer.status, MilpStatus::Infeasible, "trial {trial}");
            }
        }
    }

    #[test]
    fn total_and_slacks_are_recovered_together_with_either_sign() {
        // The middle equality defines a signed cost. The others
        // impose x + y <= 3 and y >= 1 in the original coordinates.
        for scale in [-4., -0.5, 0.25, 1., 2.] {
            for sign in [-1., 1.] {
                let p = Problem::maximize(
                    vec![0., sign, 0., 0., 0.],
                    Csr::from_triplets(
                        3,
                        5,
                        [
                            (0, 0, 1.),
                            (0, 2, 1.),
                            (0, 4, 1.),
                            (1, 0, 2. * scale),
                            (1, 1, -scale * sign),
                            (1, 2, -3. * scale),
                            (2, 2, 1.),
                            (2, 3, -2.),
                        ],
                    )
                    .unwrap(),
                    Bounds::equal_to(vec![3., 4. * scale, 1.]).unwrap(),
                    Bounds::new(
                        vec![0., f64::NEG_INFINITY, 0., 0., 0.],
                        vec![3., f64::INFINITY, 3., f64::INFINITY, f64::INFINITY],
                    )
                    .unwrap(),
                )
                .unwrap()
                .with_offset(0.25)
                .unwrap();

                let ids = [2, 0];
                assert!(project(&p, &ids, || true).is_none());
                let r = project(&p, &ids, || false).unwrap();
                assert_eq!(r.columns, [0, 2]);
                assert_eq!(r.integers, [1, 0]);
                assert_eq!(r.problem.objective(), [2., -3.]);
                assert_eq!(r.problem.offset(), -3.75);
                assert_eq!(r.problem.row_bounds().lower(), [f64::NEG_INFINITY, 1.]);
                assert_eq!(r.problem.row_bounds().upper(), [3., f64::INFINITY]);
                assert_eq!(r.expand(&p, vec![0., 2.]), [0., -10. * sign, 2., 0.5, 1.]);
                let answer = solve_milp(&p, &ids, Settings::default(), 64).unwrap();
                assert_eq!(answer.status, MilpStatus::Optimal);
                let best = answer.incumbent.unwrap();
                assert_eq!(best.objective, -2.75);
                assert_eq!(best.x, [2., -3. * sign, 1., 0., 0.]);
            }
        }
    }

    #[test]
    fn shifted_total_avoids_rounding_the_cost_twice() {
        // With x=w=1 the exact objective is just above the midpoint
        // between 3 and its successor. Rounding y first gives a tie.
        let tail = 5. * 2f64.powi(-54);

        for sign in [1., -1.] {
            let p = Problem::minimize(
                vec![0., 0., sign],
                Csr::from_triplets(
                    2,
                    3,
                    [
                        (0, 0, 1.),
                        (0, 1, tail),
                        (0, 2, -sign),
                        (1, 0, 1.),
                        (1, 1, 1.),
                    ],
                )
                .unwrap(),
                Bounds::equal_to(vec![0., 2.]).unwrap(),
                Bounds::new(vec![0., 0., f64::NEG_INFINITY], vec![1., 1., f64::INFINITY]).unwrap(),
            )
            .unwrap()
            .with_offset(2.)
            .unwrap();

            let ids = &[0, 1];
            let reduced = project(&p, ids, || false).unwrap();
            let cost = reduced.problem.objective_value(&[1., 1.]);
            assert_eq!(cost, 3f64.next_up());
            let mut expected = cost;
            let x = reduced.expand_at(&p, vec![1., 1.], Some(&mut expected));
            assert_eq!(expected, cost);
            assert_eq!(p.objective_value(&x), cost);
            let result = solve_milp(&p, ids, Settings::default(), 64).unwrap();
            assert_eq!(result.status, MilpStatus::Optimal);
            assert_eq!(result.best_bound, Some(cost));
            let point = result.incumbent.unwrap();
            assert_eq!(point.objective, cost);
            assert!(point.violation <= f64::EPSILON);
        }
    }

    #[test]
    fn a_free_cost_column_can_skip_the_projected_objective() {
        // 84 - 52 - 2^-48 is representable. Neither binary64
        // neighbor of -52 - 2^-48 produces it after adding 84.
        let tail = 2f64.powi(-48);
        let target = 32f64.next_down();

        for sense in [1., -1.] {
            for price in [1., -1.] {
                let build = if sense > 0. {
                    Problem::minimize
                } else {
                    Problem::maximize
                };

                let p = build(
                    vec![0., 0., price],
                    Csr::from_triplets(
                        2,
                        3,
                        [
                            (0, 0, -52.),
                            (0, 1, -tail),
                            (0, 2, -price),
                            (1, 0, 1.),
                            (1, 1, 1.),
                        ],
                    )
                    .unwrap(),
                    Bounds::equal_to(vec![0., 2.]).unwrap(),
                    Bounds::new(vec![0., 0., f64::NEG_INFINITY], vec![1., 1., f64::INFINITY])
                        .unwrap(),
                )
                .unwrap()
                .with_offset(84.)
                .unwrap();

                let ids = &[0, 1];
                let reduced = project(&p, ids, || false).unwrap();
                assert_eq!(reduced.problem.objective_value(&[1., 1.]), target);
                let result = solve_milp(&p, ids, Settings::default(), 64).unwrap();
                assert_eq!(result.status, MilpStatus::Optimal);
                assert_eq!(result.best_bound, Some(target));
                let point = result.incumbent.unwrap();
                assert_eq!(point.objective, p.objective_value(&point.x));
                assert_eq!(sense * (point.objective - target), tail);
                assert!(point.violation <= tail);
                assert_eq!(result.gap, Some(tail / point.objective));
            }
        }
    }

    #[test]
    fn an_adjacent_cost_must_still_close_the_gap() {
        // The defining equality misses by less than 10^-17, but
        // adjoining values of the cost column give 0 or 128 for a
        // projected objective of 1. Neither justifies an optimum.
        let price = 2f64.powi(60);
        let p = Problem::minimize(
            vec![0., 0., price],
            Csr::from_triplets(
                2,
                3,
                [
                    (0, 0, 1.),
                    (0, 1, -price.recip()),
                    (0, 2, 1.),
                    (1, 0, 1.),
                    (1, 1, 1.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![0., 2.]).unwrap(),
            Bounds::new(vec![0., 0., f64::NEG_INFINITY], vec![1., 1., f64::INFINITY]).unwrap(),
        )
        .unwrap()
        .with_offset(price)
        .unwrap();

        let ids = &[0, 1];
        let reduced = project(&p, ids, || false).unwrap();
        let mut cost = reduced.problem.objective_value(&[1., 1.]);
        assert_eq!(cost, 1.);
        let x = reduced.expand_at(&p, vec![1., 1.], Some(&mut cost));
        assert_eq!(p.objective_value(&x), 128.);
        let result = solve_milp(&p, ids, Settings::default(), 64).unwrap();
        assert_eq!(result.status, MilpStatus::NumericalError);
        assert!(result.incumbent.is_none() && result.gap.is_none());
    }

    #[test]
    fn keep_bounded_integer_shared_and_inexact_cost_columns() {
        let model = |pivot: f64, ub: f64, extra: bool, offset: f64| {
            let mut rows = vec![(0, 0, 1.), (0, 1, pivot), (1, 0, 1.)];

            if extra {
                rows.push((1, 1, 1.));
            }

            Problem::minimize(
                vec![0., 1.],
                Csr::from_triplets(2, 2, rows).unwrap(),
                Bounds::equal_to(vec![1., 0.]).unwrap(),
                Bounds::new(vec![0., f64::NEG_INFINITY], vec![1., ub]).unwrap(),
            )
            .unwrap()
            .with_offset(offset)
            .unwrap()
        };

        let free = f64::INFINITY;
        let base = model(1., free, false, 0.);
        assert!(project(&base, &[0], || false).is_some());
        assert!(project(&base, &[1], || false).is_none());

        for p in [
            model(1., 2., false, 0.),
            model(1., free, true, 0.),
            model(3., free, false, 0.),
            model(1., free, false, 1e20),
        ] {
            assert!(project(&p, &[0], || false).is_none());
        }
    }

    #[test]
    fn keep_priced_bounded_shared_and_integer_columns() {
        let p = Problem::minimize(
            vec![1., 0., 0., 0., 0.],
            Csr::from_triplets(
                2,
                5,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (0, 2, 1.),
                    (1, 2, -1.),
                    (1, 3, 1.),
                    (1, 4, 1.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![5., 1.]).unwrap(),
            Bounds::new(
                vec![0., 0., 0., 0., -1.],
                vec![
                    f64::INFINITY,
                    2.,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                ],
            )
            .unwrap(),
        )
        .unwrap();
        assert!(project(&p, &[3], || false).is_none());
    }
}
