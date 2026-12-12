//! Optimality measures in `f64` on the original problem.
//!
//! Whatever precision the iteration runs in, a candidate is judged here.
//! Signs follow the Lagrangian `cᵀx − yᵀAx + p(y)` of the minimization form:
//! a positive multiplier pushes against a row's lower bound and a negative
//! one against its upper bound, and the reduced costs are `c − Aᵀy`.

use super::conic::cone_distance;
use super::scaling::{bound_norm, norm};
use crate::problem::Problem;

/// Objective values and relative residuals of a primal-dual candidate.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Kkt {
    /// `cᵀx + c₀` in minimization form.
    pub(crate) primal_objective: f64,
    /// The dual bound certified by `y`, in minimization form.
    pub(crate) dual_objective: f64,
    /// Constraint and bound violation over `1 + ‖b‖`.
    pub(crate) primal: f64,
    /// Relative dual infeasibility, scaled by the stationarity terms for QP.
    pub(crate) dual: f64,
    /// Objective gap over `1 + |primal| + |dual|`.
    pub(crate) gap: f64,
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

    let mut primal_sq = 0.0;
    let mut dual_sq = 0.0;
    let mut dual_objective = sign * problem.offset();
    let Products { activity, aty, qx } = products;
    activity.clear();
    aty.clear();
    aty.resize(problem.num_vars(), 0.0);
    let mut cones = problem.cones().iter();
    let mut cone = cones.next();
    let mut offset_norm = 0.0_f64;
    let (mut cone_primal, mut cone_dual) = (0.0_f64, 0.0_f64);

    for (row, &multiplier) in y.iter().enumerate() {
        let (indices, values) = a.row(row);
        let mut row_activity = 0.0;

        for (&col, value) in indices.iter().zip(values) {
            row_activity += value * x[col as usize];
            aty[col as usize] += value * multiplier;
        }
        activity.push(row_activity);

        if let Some(block) = cone
            && block.rows().contains(&row)
        {
            if row + 1 == block.rows().end {
                let values = &activity[block.rows()];
                let multipliers = &y[block.rows()];
                let affine = values.iter().zip(block.offset()).map(|(a, b)| a + b);
                cone_primal = cone_primal.hypot(cone_distance(affine));
                cone_dual = cone_dual.hypot(cone_distance(multipliers.iter().copied()));

                for (&y, &offset) in multipliers.iter().zip(block.offset()) {
                    dual_objective -= y * offset;
                    offset_norm = offset_norm.hypot(offset);
                }

                cone = cones.next();
            }
        } else {
            let (lower, upper) = (rows.lower()[row], rows.upper()[row]);
            primal_sq += (row_activity - row_activity.clamp(lower, upper)).powi(2);
            price(multiplier, lower, upper, &mut dual_objective, &mut dual_sq);
        }
    }

    let mut primal_objective = sign * problem.offset();

    qx.clear();

    if let Some(q) = problem.quadratic() {
        qx.extend((0..x.len()).map(|row| sign * q.row_dot(row, x)));
        let quadratic = 0.5 * x.iter().zip(qx.iter()).map(|(x, qx)| x * qx).sum::<f64>();
        primal_objective += quadratic;
        dual_objective -= quadratic;
    }
    for col in 0..problem.num_vars() {
        let cost = sign * problem.objective()[col];
        let (lower, upper) = (vars.lower()[col], vars.upper()[col]);
        primal_objective += cost * x[col];
        primal_sq += (x[col] - x[col].clamp(lower, upper)).powi(2);
        price(
            cost + qx.get(col).copied().unwrap_or(0.0) - aty[col],
            lower,
            upper,
            &mut dual_objective,
            &mut dual_sq,
        );
    }

    let b_norm = bound_norm(rows.lower(), rows.upper()).hypot(offset_norm);
    let mut dual_scale = norm(problem.objective());
    let quadratic = problem.quadratic().is_some();
    let general = quadratic || !problem.cones().is_empty();

    if quadratic {
        // A quadratic or constraint term may dominate a small linear cost.
        dual_scale = dual_scale.max(norm(qx)).max(norm(aty));
    }
    Kkt {
        primal_objective,
        dual_objective,
        primal: if !general || (b_norm.is_finite() && cone_primal.is_finite()) {
            primal_sq.sqrt().hypot(cone_primal) / (1.0 + b_norm)
        } else {
            f64::NAN
        },
        dual: if !general || (dual_scale.is_finite() && cone_dual.is_finite()) {
            dual_sq.sqrt().hypot(cone_dual) / (1.0 + dual_scale)
        } else {
            f64::NAN
        },
        gap: (primal_objective - dual_objective).abs()
            / (1.0 + primal_objective.abs() + dual_objective.abs()),
    }
}

/// Accounts for one multiplier: it contributes to the dual objective through
/// the finite bound it prices, or to the dual residual when that bound is
/// absent.
fn price(multiplier: f64, lower: f64, upper: f64, objective: &mut f64, residual_sq: &mut f64) {
    let bound = if multiplier > 0.0 { lower } else { upper };

    if multiplier == 0.0 {
    } else if bound.is_finite() {
        *objective += bound * multiplier;
    } else {
        *residual_sq += multiplier * multiplier;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::Bounds;
    use crate::sparse::Csr;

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
    fn an_undefined_measure_makes_the_worst_undefined() {
        let kkt = Kkt {
            primal_objective: 0.0,
            dual_objective: 0.0,
            primal: 0.0,
            dual: f64::NAN,
            gap: 0.0,
        };
        assert!(kkt.worst().is_nan());
    }
}
