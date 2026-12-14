//! Rows that hold only while a binary column takes one value.

use super::{Incumbent, MilpError, SettingsError, candidate};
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

/// Replaces the indicators by big-M rows, which are exact for binary columns.
///
/// Let z be the column and `[min, max]` the row's activity range over the
/// variable bounds. Enforced at z = 1, the upper side becomes
/// `aᵀx + (max − upper)·z ≤ max`: `aᵀx ≤ upper` at z = 1 and `aᵀx ≤ max`,
/// which always holds, at z = 0. The lower side and z = 0 are symmetric.
/// Free rows, such as the indicator rows of a parsed model, constrain
/// nothing and are left out.
pub(super) fn reformulate(
    problem: &Problem,
    integer_columns: &[usize],
    indicators: &[Indicator],
) -> Result<Problem, MilpError> {
    if problem.quadratic().is_some() || !problem.cones().is_empty() {
        return Err(MilpError::Relaxation(
            SettingsError::UnsupportedSimplexProblem,
        ));
    }
    let a = problem.constraints();
    let rows = problem.row_bounds();
    let vars = problem.var_bounds();

    let mut integral = vec![false; problem.num_vars()];

    for &j in integer_columns {
        if let Some(flag) = integral.get_mut(j) {
            *flag = true;
        }
    }

    let mut entries = Vec::new();
    let (mut lower, mut upper) = (Vec::new(), Vec::new());
    let mut push = |row: usize, switch: Option<(usize, f64)>, low: f64, high: f64| {
        let (cols, values) = a.row(row);
        let new = lower.len();
        entries.extend(cols.iter().zip(values).map(|(&j, &v)| (new, j as usize, v)));
        entries.extend(switch.map(|(z, v)| (new, z, v)));
        lower.push(low);
        upper.push(high);
    };

    for i in 0..problem.num_rows() {
        if rows.lower()[i] > f64::NEG_INFINITY || rows.upper()[i] < f64::INFINITY {
            push(i, None, rows.lower()[i], rows.upper()[i]);
        }
    }

    for (k, indicator) in indicators.iter().enumerate() {
        let &Indicator {
            row,
            column: z,
            value,
            lower: low,
            upper: high,
        } = indicator;

        if row >= problem.num_rows()
            || !integral.get(z).is_some_and(|&flag| flag)
            || vars.lower()[z] < 0.
            || vars.upper()[z] > 1.
            || !(low <= high && low < f64::INFINITY && high > f64::NEG_INFINITY)
        {
            return Err(MilpError::InvalidIndicator(k));
        }
        let (cols, values) = a.row(row);
        // A stored zero times an infinite bound would make the range NaN.
        let (min, max) = cols.iter().zip(values).filter(|&(_, &v)| v != 0.).fold(
            (0., 0.),
            |(min, max), (&j, &v)| {
                let ends = (v * vars.lower()[j as usize], v * vars.upper()[j as usize]);
                (min + ends.0.min(ends.1), max + ends.0.max(ends.1))
            },
        );

        let unbounded = || MilpError::UnboundedIndicator(row);

        if high < max {
            let big = max - high;

            if !big.is_finite() {
                return Err(unbounded());
            }

            if value {
                push(row, Some((z, big)), f64::NEG_INFINITY, max);
            } else {
                push(row, Some((z, -big)), f64::NEG_INFINITY, high);
            }
        }

        if low > min {
            let big = low - min;

            if !big.is_finite() {
                return Err(unbounded());
            }

            if value {
                push(row, Some((z, -big)), min, f64::INFINITY);
            } else {
                push(row, Some((z, big)), low, f64::INFINITY);
            }
        }
    }

    // Every big-M coefficient is finite, so only the matrix size can fail.
    let matrix = Csr::from_triplets(lower.len(), problem.num_vars(), entries)
        .map_err(|_| MilpError::Relaxation(SettingsError::SimplexTooLarge))?;

    let build = match problem.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };

    Ok(build(
        problem.objective().to_vec(),
        matrix,
        Bounds::new(lower, upper).expect("big-M rows have ordered bounds"),
        vars.clone(),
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

    let mut enforced = problem.clone();
    enforced
        .set_row_bounds(Bounds::new(lower, upper).ok()?)
        .ok()?;
    candidate(&enforced, x, integer_columns, tolerance)
}
