//! Rows that hold only while a binary column takes one value.

mod paths;
pub(super) mod project;
mod ruler;
mod shop;

use super::rounding::{product, sum};
use super::{Incumbent, MilpError, SettingsError, candidate_on_rows};
use crate::pdlp::presolve;
use crate::{Bounds, Csr, Problem, Sense};

/// A row that must hold only while a binary column takes one value.
///
/// The coefficients are row [`row`](Self::row) of the problem's constraint
/// matrix. While column [`column`](Self::column) equals [`value`](Self::value),
/// the row's activity must lie in `[lower, upper]`. The problem's own bounds
/// on that row apply regardless, so a row that holds only conditionally is
/// free in the problem, as [`parse_mps`](crate::parse_mps) leaves it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Indicator {
    /// Zero-based row whose coefficients the condition uses.
    pub row: usize,
    /// Zero-based integer column with bounds within `[0, 1]`.
    pub column: usize,
    /// The row holds while the column is one if `true`, zero if `false`.
    pub value: bool,
    /// Lower bound on the activity while the row holds; may be `-∞`.
    pub lower: f64,
    /// Upper bound on the activity while the row holds; may be `+∞`.
    pub upper: f64,
}

pub(super) fn validate(
    problem: &Problem,
    integer_columns: &[usize],
    indicators: &[Indicator],
) -> Result<(), MilpError> {
    if problem.quadratic().is_some() || !problem.cones().is_empty() {
        return Err(MilpError::Relaxation(
            SettingsError::UnsupportedSimplexProblem,
        ));
    }
    let vars = problem.var_bounds();

    let mut integral = vec![false; problem.num_vars()];

    for &j in integer_columns {
        *integral.get_mut(j).ok_or(MilpError::InvalidColumn(j))? = true;
    }

    for (k, indicator) in indicators.iter().enumerate() {
        let &Indicator {
            row,
            column: z,
            lower: low,
            upper: high,
            ..
        } = indicator;

        if row >= problem.num_rows()
            || !integral.get(z).is_some_and(|&flag| flag)
            || vars.lower()[z] < 0.
            || vars.upper()[z] > 1.
            || !(low <= high && low < f64::INFINITY && high > f64::NEG_INFINITY)
        {
            return Err(MilpError::InvalidIndicator(k));
        }
    }
    Ok(())
}

/// Sizes each inequality over the box with the switch substituted.
/// Outward rounding may relax a row, so recheck the original before
/// accepting a point. Inward rounding could silently lose the optimum.
pub(super) fn reformulate(
    problem: &Problem,
    indicators: &[Indicator],
    hint: Option<&mut Incumbent>,
    expired: impl Fn() -> bool,
) -> Result<Problem, MilpError> {
    let a = problem.constraints();
    let rows = problem.row_bounds();
    let vars = problem.var_bounds();

    let mut entries = Vec::new();
    let (mut lower, mut upper) = (Vec::new(), Vec::new());
    let mut push = |row: usize, switch: Option<(usize, usize, f64)>, low: f64, high: f64| {
        let (cols, values) = a.row(row);
        let new = lower.len();

        for (&j, &v) in cols.iter().zip(values) {
            if !switch.is_some_and(|(z, _, _)| z == j as usize) {
                entries.push((new, j as usize, v));
            }
        }

        entries.extend(switch.map(|(_, z, v)| (new, z, v)));
        lower.push(low);
        upper.push(high);
    };

    for i in 0..problem.num_rows() {
        if rows.lower()[i] > f64::NEG_INFINITY || rows.upper()[i] < f64::INFINITY {
            push(i, None, rows.lower()[i], rows.upper()[i]);
        }
    }

    // Only unconditional rows can tighten inactive bounds and force
    // switches. A finite but loose box can be just as harmful as an
    // infinite endpoint when computing the disjunction's coefficient.
    let implied = presolve::propagate(problem, None, expired);
    let bounds = match &implied {
        presolve::Reduction::Tightened(b) => b,
        _ => vars,
    };

    let mut complements = std::collections::BTreeMap::new();

    for &Indicator {
        row,
        column: z,
        value,
        lower: low,
        upper: high,
    } in indicators
    {
        let on = f64::from(value);

        if on < bounds.lower()[z] || on > bounds.upper()[z] {
            continue;
        }
        if bounds.lower()[z] > 0. || bounds.upper()[z] < 1. {
            push(row, None, low, high);
            continue;
        }

        let (cols, values) = a.row(row);

        for (sign, side) in [(1., high), (-1., -low)] {
            if !side.is_finite() {
                continue;
            }
            // Normalize to w x ≤ rhs when active, w x ≤ limit otherwise.
            let (mut rhs, mut limit) = (side, 0.);

            for (&j, &v) in cols.iter().zip(values) {
                let j = j as usize;
                let coef = sign * v;

                if j == z {
                    rhs = sum(rhs, -on * coef).1;
                } else if coef != 0. {
                    let bound = if coef > 0. {
                        bounds.upper()[j]
                    } else {
                        bounds.lower()[j]
                    };
                    limit = sum(limit, product(coef, bound).1).1;
                }
            }

            if !limit.is_finite() || !rhs.is_finite() {
                return Err(MilpError::UnboundedIndicator(row));
            }
            if limit <= rhs {
                continue;
            }

            // If limit - rhs rounds, cancellation at z = 1 can lose the
            // active side entirely. Use q = 1 - z for these rows, so the
            // active coefficient vanishes and rhs stays explicit.
            let (low_m, high_m) = sum(limit, -rhs);
            let (col, coef, bound) = if !value {
                (z, -high_m, rhs)
            } else if low_m == high_m {
                (z, low_m, limit)
            } else {
                let next = problem.num_vars() + complements.len();
                let q = *complements.entry(z).or_insert(next);
                (q, -high_m, rhs)
            };

            if !coef.is_finite() {
                return Err(MilpError::UnboundedIndicator(row));
            }

            if sign > 0. {
                push(row, Some((z, col, coef)), f64::NEG_INFINITY, bound);
            } else {
                push(row, Some((z, col, -coef)), -bound, f64::INFINITY);
            }
        }
    }

    let mut cost = problem.objective().to_vec();
    let mut lo = vars.lower().to_vec();
    let mut hi = vars.upper().to_vec();

    if let Some(point) = hint {
        point.x.resize(problem.num_vars() + complements.len(), 0.);

        for (&z, &q) in &complements {
            point.x[q] = 1. - point.x[z];
        }
    }

    for (z, q) in complements {
        let i = lower.len();
        entries.extend([(i, z, 1.), (i, q, 1.)]);
        lower.push(1.);
        upper.push(1.);
        cost.push(0.);
        lo.push(0.);
        hi.push(1.);
    }

    let matrix = Csr::from_triplets(lower.len(), cost.len(), entries)
        .map_err(|_| MilpError::Relaxation(SettingsError::SimplexTooLarge))?;

    let build = match problem.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };

    Ok(build(
        cost,
        matrix,
        Bounds::new(lower, upper).expect("big-M rows have ordered bounds"),
        Bounds::new(lo, hi).expect("unit complements preserve ordered bounds"),
    )
    .and_then(|p| p.with_offset(problem.offset()))
    .expect("the objective and variables of a valid problem"))
}

/// Checks a point against the problem with each indicator row enforced
/// where its column takes the indicator's value.
pub(super) fn verify(
    problem: &Problem,
    integer_columns: &[usize],
    indicators: &[Indicator],
    x: Vec<f64>,
    tolerance: f64,
) -> Option<Incumbent> {
    let rows = problem.row_bounds();
    let (mut lower, mut upper) = (rows.lower().to_vec(), rows.upper().to_vec());

    for indicator in indicators
        .iter()
        .filter(|i| x[i.column].round() == f64::from(i.value))
    {
        lower[indicator.row] = lower[indicator.row].max(indicator.lower);
        upper[indicator.row] = upper[indicator.row].min(indicator.upper);
    }

    candidate_on_rows(
        problem,
        &Bounds::new(lower, upper).ok()?,
        x,
        integer_columns,
        tolerance,
    )
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    gates: &[Indicator],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    if p.num_vars() > 100_000 || p.num_rows() > 100_000 || p.constraints().nnz() > 500_000 || stop()
    {
        return None;
    }

    // Keep every integer activity within exact binary64 range.
    if p.var_bounds()
        .lower()
        .iter()
        .chain(p.var_bounds().upper())
        .any(|v| v.abs() > 1e4 || v.fract() != 0.)
        || p.constraints()
            .values()
            .iter()
            .any(|v| v.abs() > 1e5 || v.fract() != 0.)
    {
        return None;
    }

    if p.objective().iter().all(|&c| c == 0.) {
        paths::trial(p, ids, gates, stop)
    } else {
        ruler::trial(p, ids, gates, &stop).or_else(|| shop::trial(p, ids, gates, &stop))
    }
}

// Try integer values even for auxiliary continuous columns. Rounding
// here affects only the proposed point, never a node's actual box.
fn complete(
    p: &Problem,
    gates: &[Indicator],
    lo: &mut [f64],
    hi: &mut [f64],
    stop: impl Fn() -> bool,
) -> Option<()> {
    let rows = p.row_bounds();

    for _ in 0..64 {
        let mut changed = false;
        let plain = (0..p.num_rows()).map(|i| (i, rows.lower()[i], rows.upper()[i], None));
        let conditional = gates.iter().map(|g| {
            (
                g.row,
                g.lower,
                g.upper,
                Some((g.column, f64::from(g.value))),
            )
        });

        for (i, l, u, gate) in plain.chain(conditional) {
            if i % 256 == 0 && stop() {
                return None;
            }
            let (cols, v) = p.constraints().row(i);

            for (sign, b) in [(1., u), (-1., -l)] {
                if !b.is_finite() {
                    continue;
                }
                let mut slack = b;

                for (&j, &a) in cols.iter().zip(v) {
                    let j = j as usize;
                    let c = sign * a;
                    slack -= c * if c > 0. { lo[j] } else { hi[j] };
                }
                if let Some((z, on)) = gate {
                    if lo[z] != hi[z] {
                        if slack < 0. {
                            lo[z] = 1. - on;
                            hi[z] = 1. - on;
                            changed = true;
                        }

                        continue;
                    }
                    if lo[z] != on {
                        continue;
                    }
                }

                if slack < 0. {
                    return None;
                }

                for (&j, &a) in cols.iter().zip(v) {
                    let j = j as usize;
                    let c = sign * a;
                    let width = (slack / c.abs()).floor();

                    if hi[j] - lo[j] > width {
                        if c > 0. {
                            hi[j] = lo[j] + width;
                        } else {
                            lo[j] = hi[j] - width;
                        }

                        changed = true;
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }

    lo.iter().all(|v| v.is_finite()).then_some(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn conditional_rows_enclose_both_switch_states() {
        // At z=1 a nearest-rounded 1e16 - 1 would exclude x=1. At z=0
        // the entire box must remain feasible. Check the exact integer
        // inequality so rounding in the test cannot hide the lost unit.
        for sign in [1., -1.] {
            for value in [true, false] {
                let p = Problem::maximize(
                    vec![1., 0.],
                    Csr::from_triplets(1, 2, [(0, 0, sign), (0, 1, 3. * sign)]).unwrap(),
                    Bounds::free(1),
                    Bounds::new(vec![0., 0.], vec![1e16, 1.]).unwrap(),
                )
                .unwrap();

                let rhs = 1. + 3. * f64::from(value);
                let gate = Indicator {
                    row: 0,
                    column: 1,
                    value,
                    lower: if sign < 0. { -rhs } else { f64::NEG_INFINITY },
                    upper: if sign > 0. { rhs } else { f64::INFINITY },
                };
                let result = reformulate(&p, &[gate], None, || false).unwrap();
                let (cols, coeff) = result.constraints().row(0);
                assert_eq!(cols, [0, if value { 2 } else { 1 }]);
                assert_eq!(coeff[0], sign);
                let bound = if sign > 0. {
                    result.row_bounds().upper()[0]
                } else {
                    -result.row_bounds().lower()[0]
                };

                let limit = |z: bool| {
                    bound as i128
                        - (sign * coeff[1]) as i128 * i128::from(if value { !z } else { z })
                };
                assert_eq!(limit(value), 1);
                assert!(limit(!value) >= 10_000_000_000_000_000);
            }
        }
    }
}
