//! Optimality measures in `f64` on the original problem.
//!
//! Whatever precision the iteration runs in, a candidate is judged here.
//! Signs follow the Lagrangian `cᵀx − yᵀAx + p(y)` of the minimization form:
//! a positive multiplier pushes against a row's lower bound and a negative
//! one against its upper bound, and the reduced costs are `c − Aᵀy`.

use super::conic::{affine_distance, cone_distance, cone_norm};
use super::scaling::{bound_norm, norm};
use crate::problem::Problem;
use crate::scalar::Dot;

/// Objective values and relative residuals of a primal-dual candidate.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Kkt {
    /// `cᵀx + c₀` in minimization form.
    pub(crate) primal_objective: f64,
    /// The dual bound certified by `y`, in minimization form.
    pub(crate) dual_objective: f64,
    /// Bound violation and constraint violation over `1 + ‖b‖`. Rows count
    /// once at the worse of the point and its projection. Also enforce
    /// the largest violation relative to each row, column or cone.
    pub(crate) primal: f64,
    pub(crate) global_primal: f64,
    /// Relative dual infeasibility, scaled by the stationarity terms for QP.
    pub(crate) dual: f64,
    /// Normwise residual before the per-column and per-cone checks.
    pub(crate) global_dual: f64,
    /// Objective gap over `1 + |primal| + |dual|`. For quadratic objectives
    /// the gap's terms count at their size, so none can offset another.
    pub(crate) gap: f64,
    /// Sum of absolute row and variable gap terms, for LP price repair.
    #[cfg(feature = "direct")]
    pub(crate) complementarity: f64,
    /// The divisor of `primal`, `1 + ‖b‖`.
    #[cfg(feature = "direct")]
    pub(crate) primal_scale: f64,
    /// The divisor of `dual`.
    #[cfg(feature = "direct")]
    pub(crate) dual_scale: f64,
}

impl Kkt {
    /// The largest of the three measures, or NaN when any of them is NaN.
    pub(crate) fn worst(&self) -> f64 {
        // `f64::max` drops a NaN operand, which would let a point with one
        // undefined measure pass as optimal.
        if self.primal.is_nan() || self.dual.is_nan() || self.gap.is_nan() {
            return f64::NAN;
        }
        self.primal.max(self.dual).max(self.gap)
    }
}

// f64::max silently discards a single NaN. An undefined residual must fail.
fn worse(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}

// Keep the fast sum of squares in the ordinary range. Fold exceptional
// terms into a scaled norm before a square or a partial sum overflows.
#[derive(Default)]
struct ResidualNorm {
    squares: f64,
    scaled: f64,
}

impl ResidualNorm {
    fn add(&mut self, value: f64) {
        if value == 0. {
            return;
        }
        let square = value * value;
        let sum = self.squares + square;

        if square.is_normal() && sum.is_finite() {
            self.squares = sum;
        } else {
            self.scaled = self.scaled.hypot(self.squares.sqrt()).hypot(value);
            self.squares = 0.;
        }
    }

    fn with_cones(self, cones: f64) -> f64 {
        self.squares.sqrt().hypot(self.scaled.hypot(cones))
    }
}

/// The two products an evaluation computes, kept for the caller to reuse.
#[derive(Default)]
pub(crate) struct Products {
    /// `A x`.
    pub(crate) activity: Vec<f64>,
    /// `Aᵀ y`.
    pub(crate) aty: Vec<f64>,
    /// `Q x` in minimization form, empty for linear objectives.
    pub(crate) qx: Vec<f64>,
}

/// Evaluates `x` and `y` against `problem`, leaving `A x` and `Aᵀ y` in
/// `products`.
///
/// `y` is the multiplier vector of the minimization form: for a maximization
/// problem the caller passes the negated user-facing duals.
pub(crate) fn evaluate(problem: &Problem, x: &[f64], y: &[f64], products: &mut Products) -> Kkt {
    let sign = problem.sense().sign();
    let a = problem.constraints();
    let (rows, vars) = (problem.row_bounds(), problem.var_bounds());

    let mut primal_norm = ResidualNorm::default();
    let mut dual_norm = ResidualNorm::default();
    let mut column_dual = 0.0_f64;
    let mut primal_objective = Dot::default();
    primal_objective.accumulate(sign, problem.offset());
    let mut dual_objective = primal_objective;
    let Products { activity, aty, qx } = products;
    activity.clear();
    activity.reserve_exact(problem.num_rows());
    aty.clear();
    aty.resize(problem.num_vars(), 0.0);

    // Reuse the Hessian workspace until all column prices are complete.
    let aty_error = &mut *qx;
    aty_error.clear();
    aty_error.resize(problem.num_vars(), 0.);

    // Fix the common length while scattering into both components.
    let aty = aty.as_mut_slice();
    let aty_error = aty_error.as_mut_slice();
    let x = &x[..problem.num_vars()];

    let mut cones = problem.cones().iter();
    let mut cone = cones.next();
    let mut cone_values = Vec::new();
    let mut cone_price = Dot::default();
    let mut offset_norm = 0.0_f64;
    let (mut cone_primal, mut cone_dual) = (0.0_f64, 0.0_f64);
    let mut rowwise = 0.0_f64;
    // The gap's terms in magnitude: one per priced row and column, one per cone.
    let quadratic = problem.quadratic().is_some();
    let mut terms = 0.0_f64;
    // Outside its bounds a column can satisfy a row only through the
    // violation, which a large coefficient multiplies. Judge the rows at the
    // projection too, where that violation becomes a row error.
    let projected: Option<Vec<f64>> = x
        .iter()
        .zip(vars.lower().iter().zip(vars.upper()))
        .any(|(v, (l, u))| v < l || v > u)
        .then(|| {
            x.iter()
                .zip(vars.lower().iter().zip(vars.upper()))
                .map(|(v, (&l, &u))| v.clamp(l, u))
                .collect()
        });

    for (row, &multiplier) in y.iter().enumerate() {
        let (indices, values) = a.row(row);
        let mut dot = Dot::default();

        if multiplier == 0. {
            // A zero price contributes to no column unless a coefficient
            // overflowed during scaling.
            for (&col, &value) in indices.iter().zip(values) {
                let j = col as usize;
                dot.accumulate(value, x[j]);

                if !value.is_finite() {
                    aty[j] = f64::NAN;
                }
            }
        } else {
            for (&col, value) in indices.iter().zip(values) {
                let j = col as usize;
                dot.accumulate(*value, x[j]);
                let mut column = Dot {
                    sum: aty[j],
                    error: aty_error[j],
                };
                column.accumulate(*value, multiplier);
                aty[j] = column.sum;
                aty_error[j] = column.error;
            }
        }
        let row_activity = dot.value();
        activity.push(row_activity);

        if let Some(block) = cone
            && block.rows().contains(&row)
        {
            // Keep the unshifted product for the caller. The offset can
            // cancel its high bits and expose a nonzero cone distance.
            dot.accumulate(1., block.offset()[row - block.rows().start]);
            cone_values.push(dot);

            if quadratic {
                cone_price.accumulate_scaled(multiplier, dot);
            }

            if row + 1 == block.rows().end {
                let multipliers = &y[block.rows()];
                let mut miss = affine_distance(cone_values.iter().copied());
                cone_values.clear();

                if let Some(inside) = &projected {
                    let projected_cone = block.rows().zip(block.offset()).map(|(i, b)| {
                        let mut dot = a.row_product(i, inside);
                        dot.accumulate(1., *b);
                        dot
                    });
                    miss = worse(miss, affine_distance(projected_cone));
                }

                if miss != 0. {
                    cone_primal = cone_primal.hypot(miss);
                }

                let dual_miss = cone_distance(multipliers.iter().copied());

                if dual_miss != 0. {
                    cone_dual = cone_dual.hypot(dual_miss);
                    // A large cost in an unrelated column cannot validate
                    // a multiplier outside its own dual cone.
                    let scale = multipliers.iter().fold(0_f64, |m, v| m.max(v.abs()));
                    column_dual = worse(column_dual, dual_miss / (1. + scale));
                }

                // At a zero offset the block scale is one and its
                // contribution to the dual objective vanishes. Keep
                // nonfinite multipliers on the full arithmetic path.
                if dual_miss.is_finite() && block.offset().iter().all(|&b| b == 0.) {
                    rowwise = rowwise.max(miss);
                } else {
                    let block_norm = cone_norm(block.offset().iter().copied());
                    rowwise = rowwise.max(miss / (1.0 + block_norm));
                    offset_norm = offset_norm.hypot(block_norm);

                    for (&y, &offset) in multipliers.iter().zip(block.offset()) {
                        dual_objective.accumulate(-y, offset);
                    }
                }

                if quadratic {
                    terms += cone_price.value().abs();
                    cone_price = Dot::default();
                }

                cone = cones.next();
            }
        } else {
            let (lower, upper) = (rows.lower()[row], rows.upper()[row]);
            let mut judge = |activity: Dot, point: &[f64]| {
                let miss = activity.bound_residual(lower, upper).abs();

                if miss > 0. {
                    let bound = activity.value().clamp(lower, upper);

                    if miss > rowwise * (1. + bound.abs()) {
                        let size: f64 = indices
                            .iter()
                            .zip(values)
                            .map(|(&j, a)| (a * point[j as usize]).abs())
                            .sum();
                        rowwise = rowwise.max(miss / (1. + bound.abs() + size));
                    }
                }
                miss
            };
            let mut miss = judge(dot, x);

            if let Some(inside) = &projected {
                miss = worse(miss, judge(a.row_product(row, inside), inside));
            }
            primal_norm.add(miss);

            price(
                multiplier,
                dot,
                lower,
                upper,
                &mut dual_objective,
                &mut dual_norm,
                &mut terms,
            );
        }
    }

    for col in 0..problem.num_vars() {
        let cost = sign * problem.objective()[col];
        let (lower, upper) = (vars.lower()[col], vars.upper()[col]);
        let mut stationarity = Dot {
            sum: -aty[col],
            error: -aty_error[col],
        };
        aty[col] = -stationarity.value();

        if cost != 0. {
            stationarity.accumulate(1., cost);
        }

        let gradient = if let Some(q) = problem.quadratic() {
            let product = q.row_product(col, x);
            let half = 0.5 * sign * x[col];
            primal_objective.accumulate_scaled(half, product);
            dual_objective.accumulate_scaled(-half, product);
            stationarity.accumulate_scaled(sign, product);
            aty_error[col] = sign * product.value();
            aty_error[col]
        } else {
            0.
        };
        let reduced = stationarity.value();

        if cost != 0. || !x[col].is_finite() {
            primal_objective.accumulate(cost, x[col]);
        }
        let bound = x[col].clamp(lower, upper);
        let miss = (x[col] - bound).abs();
        primal_norm.add(miss);

        if miss > 0. {
            rowwise = rowwise.max(miss / (1. + bound.abs() + x[col].abs()));
        }

        // An unrelated large cost cannot support a price at an absent bound.
        if (reduced > 0. && lower.is_infinite()) || (reduced < 0. && upper.is_infinite()) {
            let scale = cost.abs().max(gradient.abs()).max(aty[col].abs());
            column_dual = column_dual.max(reduced.abs() / (1. + scale));
        }

        price(
            reduced,
            Dot {
                sum: x[col],
                error: 0.,
            },
            lower,
            upper,
            &mut dual_objective,
            &mut dual_norm,
            &mut terms,
        );
    }

    if !quadratic {
        qx.clear();
    }

    let primal = primal_objective.value();
    let dual = dual_objective.value();
    let mut divisor = 1. + primal.abs() + dual.abs();

    // Halving both sides also protects subtraction of opposite signs.
    if divisor.is_infinite() {
        divisor = 0.5 * primal.abs() + 0.5 * dual.abs();

        for dot in [&mut primal_objective, &mut dual_objective] {
            dot.sum *= 0.5;
            dot.error *= 0.5;
        }

        terms *= 0.5;
    }

    let b_norm = bound_norm(rows.lower(), rows.upper()).hypot(offset_norm);
    let mut dual_scale = norm(problem.objective());

    if quadratic {
        // A quadratic or constraint term may dominate a small linear cost.
        dual_scale = dual_scale.max(norm(qx)).max(norm(aty));
    }
    // The signed gap sums one term per price. A violated bound or a price on
    // an infinite bound makes a negative term, and on a QP that term can
    // cancel the others far from the optimum while every residual is within
    // the tolerance of its scale. Linear programs keep the signed gap, which
    // PDHG's tolerance is defined by.
    let gap = if quadratic {
        terms
    } else {
        primal_objective.accumulate_scaled(-1., dual_objective);
        primal_objective.value().abs()
    };

    // Distinguish an exact warm optimum from a positive gap that
    // underflows after division by a large common objective offset.
    let relative_gap = gap / divisor;
    let global_primal = if b_norm.is_finite() && cone_primal.is_finite() {
        primal_norm.with_cones(cone_primal) / (1.0 + b_norm)
    } else {
        f64::NAN
    };
    let global_dual = if dual_scale.is_finite() && cone_dual.is_finite() {
        dual_norm.with_cones(cone_dual) / (1.0 + dual_scale)
    } else {
        f64::NAN
    };
    Kkt {
        primal_objective: primal,
        dual_objective: dual,
        global_primal,
        primal: worse(global_primal, rowwise),
        global_dual,
        dual: worse(column_dual, global_dual),
        gap: if gap > 0. && relative_gap == 0. {
            f64::from_bits(1)
        } else {
            relative_gap
        },
        #[cfg(feature = "direct")]
        complementarity: terms / divisor,
        #[cfg(feature = "direct")]
        primal_scale: 1.0 + b_norm,
        #[cfg(feature = "direct")]
        dual_scale: 1.0 + dual_scale,
    }
}

/// Accounts for one multiplier on `value`, the row activity or column value
/// it prices: it contributes to the dual objective through the finite bound
/// it prices, or to the dual residual when that bound is absent. Its gap term
/// `multiplier × (value − bound)`, with an absent bound as zero, adds to
/// `terms` in magnitude.
fn price(
    multiplier: f64,
    mut value: Dot,
    lower: f64,
    upper: f64,
    objective: &mut Dot,
    residual_norm: &mut ResidualNorm,
    terms: &mut f64,
) {
    let bound = if multiplier > 0.0 { lower } else { upper };

    if multiplier == 0.0 {
        return;
    }
    if !bound.is_finite() {
        residual_norm.add(multiplier);
    } else if bound != 0. || !multiplier.is_finite() {
        objective.accumulate(bound, multiplier);
        value.accumulate(-1., bound);
    }

    *terms += (multiplier * value.value()).abs();
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::Bounds;
    use crate::sparse::Csr;

    #[test]
    fn extreme_row_residuals_keep_their_relative_magnitude() {
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
            Bounds::equal_to(vec![1e200]).unwrap(),
            Bounds::free(1),
        )
        .unwrap();
        let kkt = evaluate(&p, &[0.], &[0.], &mut Products::default());
        assert_eq!(kkt.global_primal, 1.);
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(1, 1, []).unwrap(),
            Bounds::free(1),
            Bounds::free(1),
        )
        .unwrap();
        let kkt = evaluate(&p, &[0.], &[1e-200], &mut Products::default());
        assert_eq!(kkt.dual, 1e-200);
    }

    #[test]
    fn cone_boundary_resolves_a_tail_below_rounding_precision() {
        for scale in [1e-200, 1., 1e200] {
            let tail = [scale, scale, scale * 1e-8];
            let miss = cone_distance(tail.into_iter());
            let expected = 0.5e-16 * core::f64::consts::FRAC_1_SQRT_2;
            assert!((miss / scale - expected).abs() < 1e-30, "{miss:e}");
        }
    }

    #[test]
    fn exact_subnormal_side_has_zero_residual() {
        let tiny = f64::from_bits(1);
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
            Bounds::equal_to(vec![tiny]).unwrap(),
            Bounds::free(1),
        )
        .unwrap();
        let kkt = evaluate(&p, &[tiny], &[0.], &mut Products::default());
        assert_eq!(kkt.worst(), 0.);
    }

    #[test]
    fn large_finite_objectives_do_not_overflow_the_gap_scale() {
        let p = Problem::minimize(
            vec![1e307],
            Csr::from_triplets(0, 1, []).unwrap(),
            Bounds::free(0),
            Bounds::nonnegative(1),
        )
        .unwrap()
        .with_offset(1e308)
        .unwrap();
        let kkt = evaluate(&p, &[1.], &[], &mut Products::default());
        assert!((kkt.gap - 1. / 21.).abs() < 1e-16);
    }

    #[test]
    fn quadratic_gap_counts_row_slack_smaller_than_one_ulp() {
        let p = Problem::minimize(
            vec![-1., -1., 0.],
            Csr::from_triplets(1, 3, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::at_most(vec![1e16]).unwrap(),
            Bounds::free(3),
        )
        .unwrap()
        .with_offset(1e16)
        .unwrap()
        .with_quadratic(Csr::from_triplets(3, 3, [(2, 2, 1.)]).unwrap())
        .unwrap();
        let kkt = evaluate(&p, &[1e16, -1., 0.], &[-1.], &mut Products::default());
        assert_eq!(kkt.primal_objective, 1.);
        assert_eq!(kkt.dual_objective, 0.);
        assert_eq!(kkt.gap, 0.5);
    }

    #[test]
    fn small_reduced_cost_survives_subtraction_from_column_price() {
        let p = Problem::minimize(
            vec![1e16],
            Csr::from_triplets(2, 1, [(0, 0, 1.), (1, 0, 1.)]).unwrap(),
            Bounds::nonnegative(2),
            Bounds::new(vec![0.], vec![10.]).unwrap(),
        )
        .unwrap();
        let kkt = evaluate(&p, &[0.], &[1e16, 1.], &mut Products::default());
        assert_eq!(kkt.dual_objective, -10.);
        assert_eq!(kkt.gap, 10. / 11.);
    }

    #[test]
    fn quadratic_products_keep_low_bits_through_offset_and_stationarity() {
        let p = Problem::minimize(
            vec![-1e16, -2.],
            Csr::from_triplets(0, 2, []).unwrap(),
            Bounds::free(0),
            Bounds::new(vec![0., 0.], vec![2., 2.]).unwrap(),
        )
        .unwrap()
        .with_offset(5e15)
        .unwrap()
        .with_quadratic(
            Csr::from_triplets(2, 2, [(0, 0, 1e16), (0, 1, 1.), (1, 0, 1.), (1, 1, 1.)]).unwrap(),
        )
        .unwrap();

        let x = [1., 1.];
        let kkt = evaluate(&p, &x, &[], &mut Products::default());
        assert_eq!(p.objective_value(&x), -0.5);
        assert_eq!(kkt.primal_objective, -0.5);
        assert_eq!(kkt.dual_objective, -1.5);
        assert_eq!(kkt.gap, 1. / 3.);
    }

    #[test]
    fn a_sub_ulp_miss_at_a_large_row_side_is_still_measured() {
        let p = Problem::minimize(
            vec![0., 0.],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::at_most(vec![1e16]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();

        let check = |x| evaluate(&p, &[1e16, x], &[0.], &mut Products::default()).primal;
        assert_eq!(check(1.), 1e-16);
        assert_eq!(check(0.), 0.);
    }

    #[test]
    fn tiny_lp_gap_survives_a_common_offset() {
        let p = Problem::minimize(
            vec![1.],
            Csr::from_triplets(0, 1, []).unwrap(),
            Bounds::free(0),
            Bounds::nonnegative(1),
        )
        .unwrap()
        .with_offset(1e16)
        .unwrap();
        let kkt = evaluate(&p, &[1.], &[], &mut Products::default());
        assert_eq!(kkt.gap, 5e-17);
    }

    /// minimize -x0 - 2 x1  subject to  x0 + x1 <= 4,  0 <= x <= 3.
    fn problem() -> Problem {
        let a = Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, 1.0)]).unwrap();
        Problem::minimize(
            vec![-1.0, -2.0],
            a,
            Bounds::at_most(vec![4.0]).unwrap(),
            Bounds::new(vec![0.0, 0.0], vec![3.0, 3.0]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn cone_offset_exposes_activity_below_one_ulp() {
        let p = Problem::minimize(
            vec![0., 0.],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::free(2),
            Bounds::free(2),
        )
        .unwrap()
        .with_cones(vec![
            crate::SecondOrderCone::new(0, vec![-1e16, 0.]).unwrap(),
        ])
        .unwrap();

        let mut products = Products::default();
        let kkt = evaluate(&p, &[1e16, -1.], &[0., 0.], &mut products);
        assert_eq!(kkt.primal, 1e-16);
        assert_eq!(products.activity, [1e16, 0.]);
    }

    #[test]
    fn zero_offset_cone_keeps_its_local_error_and_rejects_nonfinite_prices() {
        // The large, satisfied first cone must not dilute the second.
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(4, 1, [(2, 0, 1.)]).unwrap(),
            Bounds::free(4),
            Bounds::free(1),
        )
        .unwrap()
        .with_cones(vec![
            crate::SecondOrderCone::new(0, vec![1e8, 0.]).unwrap(),
            crate::SecondOrderCone::new(2, vec![0., 0.]).unwrap(),
        ])
        .unwrap();

        let mut products = Products::default();
        let mut y = [1., 0., 0., 0.];
        let check = evaluate(&p, &[-1.], &y, &mut products);
        assert!(check.global_primal < 1e-8);
        assert_eq!(check.primal, 1.);
        assert_eq!(check.dual_objective, -1e8);

        y[3] = f64::NAN;
        let check = evaluate(&p, &[1.], &y, &mut products);
        assert!(check.dual_objective.is_nan());
        assert!(check.worst().is_nan());
    }

    #[test]
    fn the_optimal_pair_has_zero_residuals() {
        let kkt = evaluate(&problem(), &[1.0, 3.0], &[-1.0], &mut Products::default());
        assert_eq!(kkt.primal_objective, -7.0);
        assert_eq!(kkt.dual_objective, -7.0);
        assert_eq!(kkt.worst(), 0.0);
    }

    #[test]
    fn violations_show_up_in_the_matching_residual() {
        let infeasible = evaluate(&problem(), &[3.0, 3.0], &[-1.0], &mut Products::default());
        assert!(infeasible.primal > 0.0);
        assert_eq!(infeasible.dual, 0.0);
        // A positive multiplier on a row without a lower bound is dual infeasible.
        let wrong_sign = evaluate(&problem(), &[1.0, 3.0], &[1.0], &mut Products::default());
        assert!(wrong_sign.dual > 0.0);
        assert_eq!(wrong_sign.primal, 0.0);
    }

    #[test]
    fn cancellation_keeps_the_row_violation_and_quadratic_cost() {
        let x = [1e16, 1., -1e16];
        let a = Csr::from_triplets(1, 3, (0..3).map(|j| (0, j, 1.))).unwrap();
        let q =
            Csr::from_triplets(3, 3, (0..3).flat_map(|i| (0..3).map(move |j| (i, j, 1.)))).unwrap();

        let p = Problem::minimize(
            vec![0.; 3],
            a,
            Bounds::equal_to(vec![0.]).unwrap(),
            Bounds::equal_to(x.to_vec()).unwrap(),
        )
        .unwrap()
        .with_quadratic(q)
        .unwrap();

        let kkt = evaluate(&p, &x, &[0.], &mut Products::default());
        assert_eq!(kkt.primal, 1.);
        assert_eq!(kkt.primal_objective, 0.5);
        assert_eq!(p.objective_value(&x), 0.5);
    }

    #[test]
    fn zero_prices_preserve_row_activity_and_compensated_column_sums() {
        let entries = (0..4).flat_map(|i| (0..4).map(move |j| (i, j, 1.)));
        let p = Problem::minimize(
            vec![1.; 4],
            Csr::from_triplets(4, 4, entries).unwrap(),
            Bounds::equal_to(vec![1.; 4]).unwrap(),
            Bounds::free(4),
        )
        .unwrap();

        let mut products = Products::default();

        // The middle zero separates the low bit from the cancellation.
        let values = [1e16, 1., -0., -1e16];
        let kkt = evaluate(&p, &values, &values, &mut products);
        assert_eq!(products.activity, [1.; 4]);
        assert_eq!(products.aty, [1.; 4]);
        assert_eq!(kkt.worst(), 0.);
    }

    #[test]
    fn zero_costs_and_endpoints_keep_nonfinite_inputs_visible() {
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
            Bounds::new(vec![0.], vec![2.]).unwrap(),
            Bounds::nonnegative(1),
        )
        .unwrap();

        let mut products = Products::default();

        for bad in [f64::NAN, f64::INFINITY] {
            let kkt = evaluate(&p, &[bad], &[0.], &mut products);
            assert!(!kkt.primal_objective.is_finite());
            assert!(!kkt.worst().is_finite());
            let kkt = evaluate(&p, &[0.], &[bad], &mut products);
            assert!(!kkt.dual_objective.is_finite());
            assert!(!kkt.worst().is_finite());
        }

        let kkt = evaluate(&p, &[2.], &[0.], &mut products);
        assert_eq!(kkt.worst(), 0.);
        assert_eq!(products.activity, [2.]);
        assert_eq!(products.aty, [0.]);
    }

    #[test]
    fn zero_price_does_not_hide_an_overflowed_coefficient() {
        let mut a = Csr::from_triplets(1, 1, [(0, 0, f64::MAX)]).unwrap();
        a.scale(&[2.], &[1.]);
        let p = Problem::minimize(
            vec![0.],
            a,
            Bounds::equal_to(vec![0.]).unwrap(),
            Bounds::free(1),
        )
        .unwrap();

        let mut products = Products::default();
        let kkt = evaluate(&p, &[0.], &[0.], &mut products);
        assert!(!products.aty[0].is_finite());
        assert!(!kkt.worst().is_finite());
    }

    #[test]
    fn cancellation_cannot_hide_a_dual_violation() {
        let p = Problem::minimize(
            vec![0.],
            Csr::from_triplets(3, 1, (0..3).map(|i| (i, 0, 1.))).unwrap(),
            Bounds::equal_to(vec![0.; 3]).unwrap(),
            Bounds::free(1),
        )
        .unwrap();
        let kkt = evaluate(&p, &[0.], &[1e16, 1., -1e16], &mut Products::default());
        assert_eq!(kkt.dual, 1.);
    }

    #[test]
    fn a_fixed_column_cannot_mask_a_free_columns_price() {
        let p = Problem::minimize(
            vec![1e10, -1.],
            Csr::from_triplets(0, 2, []).unwrap(),
            Bounds::free(0),
            Bounds::new(vec![0., f64::NEG_INFINITY], vec![0., f64::INFINITY]).unwrap(),
        )
        .unwrap();

        let kkt = evaluate(&p, &[0., 0.], &[], &mut Products::default());
        assert_eq!(kkt.dual, 0.5);
    }

    #[test]
    fn a_bound_violation_counts_with_the_row_error_it_hides() {
        // minimize x1 subject to x1 - 1e9 x0 = 1 and x >= 0, so the optimum
        // is 1. At x0 = -1e-9 the row holds with x1 = 0 and zero prices give
        // a zero gap, but at the bound x0 = 0 the row misses by 1.
        let a = Csr::from_triplets(1, 2, [(0, 0, -1e9), (0, 1, 1.0)]).unwrap();
        let problem = Problem::minimize(
            vec![0.0, 1.0],
            a,
            Bounds::equal_to(vec![1.0]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();
        let kkt = evaluate(&problem, &[-1e-9, 0.0], &[0.0], &mut Products::default());
        assert_eq!((kkt.primal_objective, kkt.dual, kkt.gap), (0.0, 0.0, 0.0));
        // A miss of 1 over 1 + ‖b‖ with ‖b‖ at most √2.
        assert!(kkt.primal > 0.4, "{kkt:?}");
    }

    #[test]
    fn a_row_with_a_small_bound_is_judged_on_its_own_scale() {
        // x0 - x1 >= 0 misses by 1e-5 next to x0 + x1 <= 1e6. Over
        // 1 + ‖b‖ the miss looks like 1e-11, but the row sums terms near 1.
        let a = Csr::from_triplets(2, 2, [(0, 0, 1.0), (0, 1, -1.0), (1, 0, 1.0), (1, 1, 1.0)])
            .unwrap();

        let problem = Problem::minimize(
            vec![0.0, 1.0],
            a,
            Bounds::new(vec![0.0, f64::NEG_INFINITY], vec![f64::INFINITY, 1e6]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap();

        let kkt = evaluate(
            &problem,
            &[1.0, 1.0 + 1e-5],
            &[0.0, 0.0],
            &mut Products::default(),
        );
        assert!(kkt.primal > 1e-6, "{kkt:?}");
    }

    #[test]
    fn a_price_on_an_infinite_bound_cannot_close_a_quadratic_gap() {
        // minimize ½ w² − t subject to t − w <= 0 and t, w >= 0, with optimum
        // -0.5 at t = w = 1. At t = 0.25, w = 0.5 and y = -0.5 the objectives
        // agree: the row's gap term 0.125 cancels -0.125, the reduced cost
        // -0.5 of t, which points at its infinite upper bound, times t.
        let a = Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, -1.0)]).unwrap();

        let problem = Problem::minimize(
            vec![-1.0, 0.0],
            a,
            Bounds::at_most(vec![0.0]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(2, 2, [(1, 1, 1.0)]).unwrap())
        .unwrap();

        let kkt = evaluate(&problem, &[0.25, 0.5], &[-0.5], &mut Products::default());
        assert_eq!((kkt.primal_objective, kkt.dual_objective), (-0.125, -0.125));
        // Both terms at their size, 0.25, over 1 + 0.125 + 0.125.
        assert_eq!(kkt.gap, 0.2);
    }

    #[test]
    fn an_undefined_measure_makes_the_worst_undefined() {
        let kkt = Kkt {
            primal_objective: 0.0,
            dual_objective: 0.0,
            primal: 0.0,
            global_primal: 0.0,
            dual: f64::NAN,
            global_dual: f64::NAN,
            gap: 0.0,
            #[cfg(feature = "direct")]
            complementarity: 0.0,
            #[cfg(feature = "direct")]
            primal_scale: 1.0,
            #[cfg(feature = "direct")]
            dual_scale: 1.0,
        };
        assert!(kkt.worst().is_nan());
    }
}
