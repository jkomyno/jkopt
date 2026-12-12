//! LP bound propagation. The session keeps its original model and dimensions.

use super::{Bounds, Certificate, Instant, Point, Problem, Settings};

pub(super) enum Reduction {
    Unchanged,
    Tightened(Bounds),
    Conflict(Vec<f64>),
}

/// The signed row that supplied a tighter variable bound.
struct Tightening {
    row: usize,
    col: usize,
    coefficient: f64,
    lower: bool,
}

/// Expand a contradiction in the tightened box into original row multipliers.
fn explain(problem: &Problem, row: usize, sign: f64, changes: &[Tightening]) -> Reduction {
    let mut work = problem.constraints().nnz().saturating_mul(8);

    let mut y = vec![0.0; problem.num_rows()];

    let mut aty = vec![0.0; problem.num_vars()];
    let mut add = |row: usize, weight: f64, prices: &mut [f64]| {
        y[row] += weight;
        let (indices, values) = problem.constraints().row(row);

        for (&col, &a) in indices.iter().zip(values) {
            prices[col as usize] += weight * a;
        }
    };
    add(row, sign, &mut aty);

    for change in changes.iter().rev() {
        let price = aty[change.col];

        if price != 0.0 && (price < 0.0) == change.lower {
            let Some(remaining) = work.checked_sub(problem.constraints().row(change.row).0.len())
            else {
                return Reduction::Unchanged;
            };
            work = remaining;
            add(change.row, -price / change.coefficient, &mut aty);
            aty[change.col] = 0.0;
        }
    }

    Reduction::Conflict(y)
}

pub(super) fn inspect(
    problem: &Problem,
    center: &mut Point,
    settings: &Settings,
    start: Instant,
) -> Option<Certificate> {
    let expired = || {
        settings
            .time_limit
            .is_some_and(|limit| start.elapsed() >= limit)
    };

    if let Reduction::Conflict(y) = propagate(problem, Some(center), expired) {
        let proof = Certificate::Infeasible { y };
        return proof.verify(problem).then_some(proof);
    }
    None
}

pub(super) fn propagate(
    problem: &Problem,
    mut center: Option<&mut Point>,
    expired: impl Fn() -> bool,
) -> Reduction {
    let rows = problem.row_bounds();
    let vars = problem.var_bounds();
    let mut lower = vars.lower().to_vec();
    let mut upper = vars.upper().to_vec();

    let mut isolated = vec![true; problem.num_vars()];
    let mut changes = Vec::new();

    for pass in 0..8 {
        let before = changes.len();

        for row in 0..problem.num_rows() {
            if row % 256 == 0 && expired() {
                return Reduction::Unchanged;
            }
            let (indices, values) = problem.constraints().row(row);
            let entries = || {
                indices
                    .iter()
                    .zip(values)
                    .filter(|&(_, a)| *a != 0.0)
                    .map(|(&j, &a)| (j as usize, a))
            };

            for (sign, bound) in [(1.0, rows.lower()[row]), (-1.0, -rows.upper()[row])] {
                if !bound.is_finite() {
                    continue;
                }

                // For aᵀx ≥ b, isolate each aⱼxⱼ using the largest possible
                // contribution of the other columns, even if xⱼ is unbounded.
                let mut sum = 0.0;
                let mut infinite = 0;

                for (j, a) in entries() {
                    isolated[j] = false;
                    let a = sign * a;
                    let term = a * if a > 0.0 { upper[j] } else { lower[j] };

                    if term.is_finite() {
                        sum = (sum + term.next_up()).next_up();
                    } else {
                        infinite += 1;
                    }
                }
                if infinite == 0 && sum < bound {
                    return explain(problem, row, sign, &changes);
                }
                if infinite > 1 || !sum.is_finite() {
                    continue;
                }

                for (col, coefficient) in entries() {
                    let a = sign * coefficient;
                    let term = a * if a > 0.0 { upper[col] } else { lower[col] };
                    let others = if infinite == 0 {
                        (sum - term.next_down()).next_up()
                    } else if term.is_infinite() {
                        sum
                    } else {
                        continue;
                    };

                    // Round outward so replay of a certificate may safely use this box.
                    let implied = (bound - others).next_down() / a;
                    let implied = if a > 0.0 {
                        implied.next_down()
                    } else {
                        implied.next_up()
                    };
                    let current = if a > 0.0 {
                        &mut lower[col]
                    } else {
                        &mut upper[col]
                    };

                    if implied.is_finite() && (implied - *current) * a > 0.0 {
                        if changes.len() >= 1_000_000 {
                            return Reduction::Unchanged;
                        }

                        *current = implied;
                        changes.push(Tightening {
                            row,
                            col,
                            coefficient,
                            lower: a > 0.0,
                        });
                    }
                }
            }

            if pass == 0
                && (indices.is_empty()
                    || (rows.lower()[row].is_infinite() && rows.upper()[row].is_infinite()))
                && let Some(point) = &mut center
            {
                point.y[row] = 0.0;
            }
        }

        if before == changes.len() {
            break;
        }
    }

    for (col, isolated) in isolated.into_iter().enumerate() {
        if isolated && let Some(center) = &mut center {
            let cost = problem.sense().sign() * problem.objective()[col];
            let best = if cost > 0.0 { lower[col] } else { upper[col] };

            if cost != 0.0 && best.is_finite() {
                center.x[col] = best;
            }
        }
    }

    if changes.is_empty() {
        return Reduction::Unchanged;
    }

    Bounds::new(lower, upper).map_or(Reduction::Unchanged, Reduction::Tightened)
}
