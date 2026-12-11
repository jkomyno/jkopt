//! The canonical problem model.
//!
//! Every solver in the crate consumes one shape, the bounded form used by
//! HiGHS and the PDLP family:
//!
//! ```text
//! minimize    cᵀx + c₀
//! subject to  row_lower ≤ A x ≤ row_upper
//!             var_lower ≤   x ≤ var_upper
//! ```
//!
//! An equality row has equal bounds and a one-sided row has an infinite bound
//! on the other side, so no reformulation is needed between a modeling format
//! such as MPS and the solver. The model is always held in `f64`; the working
//! precision of a solve is chosen separately.

use core::fmt;

use crate::sparse::Csr;

/// Lower and upper bounds for a vector of rows or variables.
///
/// Invariants, checked at construction: both sides have the same length, no
/// entry is NaN, a lower bound is never `+∞`, an upper bound is never `-∞`,
/// and `lower[i] <= upper[i]`.
///
/// # Examples
///
/// ```
/// use jkopt::Bounds;
///
/// let rows = Bounds::new(vec![1.0, f64::NEG_INFINITY], vec![1.0, 4.0])?;
/// assert_eq!(rows.len(), 2);
/// assert!(Bounds::new(vec![2.0], vec![1.0]).is_err());
/// # Ok::<(), jkopt::ProblemError>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Bounds {
    lower: Vec<f64>,
    upper: Vec<f64>,
}

impl Bounds {
    /// Pairs lower and upper bounds. Use infinities for absent sides.
    ///
    /// # Errors
    ///
    /// Returns [`ProblemError::DimensionMismatch`] when the vectors differ in
    /// length and [`ProblemError::InvalidBounds`] when an entry is NaN, a
    /// lower bound is `+∞`, an upper bound is `-∞`, or a lower bound exceeds
    /// its upper bound.
    pub fn new(lower: Vec<f64>, upper: Vec<f64>) -> Result<Self, ProblemError> {
        if lower.len() != upper.len() {
            return Err(ProblemError::DimensionMismatch {
                what: "upper bounds",
                expected: lower.len(),
                found: upper.len(),
            });
        }
        for (index, (&lo, &hi)) in lower.iter().zip(&upper).enumerate() {
            // The negated comparison also rejects NaN on either side.
            let ordered = lo <= hi;
            if !ordered || lo == f64::INFINITY || hi == f64::NEG_INFINITY {
                return Err(ProblemError::InvalidBounds {
                    index,
                    lower: lo,
                    upper: hi,
                });
            }
        }
        Ok(Self { lower, upper })
    }

    /// `len` unbounded entries: `-∞ ≤ · ≤ +∞`.
    #[must_use]
    pub fn free(len: usize) -> Self {
        Self {
            lower: vec![f64::NEG_INFINITY; len],
            upper: vec![f64::INFINITY; len],
        }
    }

    /// `len` nonnegative entries: `0 ≤ · ≤ +∞`.
    #[must_use]
    pub fn nonnegative(len: usize) -> Self {
        Self {
            lower: vec![0.0; len],
            upper: vec![f64::INFINITY; len],
        }
    }

    /// Entries fixed to `values`, as for equality rows.
    ///
    /// # Errors
    ///
    /// Returns [`ProblemError::InvalidBounds`] when a value is not finite.
    pub fn equal_to(values: Vec<f64>) -> Result<Self, ProblemError> {
        Self::new(values.clone(), values)
    }

    /// Entries bounded above only: `-∞ ≤ · ≤ upper`.
    ///
    /// # Errors
    ///
    /// Returns [`ProblemError::InvalidBounds`] when a bound is NaN or `-∞`.
    pub fn at_most(upper: Vec<f64>) -> Result<Self, ProblemError> {
        Self::new(vec![f64::NEG_INFINITY; upper.len()], upper)
    }

    /// Entries bounded below only: `lower ≤ · ≤ +∞`.
    ///
    /// # Errors
    ///
    /// Returns [`ProblemError::InvalidBounds`] when a bound is NaN or `+∞`.
    pub fn at_least(lower: Vec<f64>) -> Result<Self, ProblemError> {
        let upper = vec![f64::INFINITY; lower.len()];
        Self::new(lower, upper)
    }

    /// Number of bounded entries.
    #[must_use]
    pub fn len(&self) -> usize {
        self.lower.len()
    }

    /// Whether there are no entries.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.lower.is_empty()
    }

    /// Lower bounds; `-∞` where absent.
    #[must_use]
    pub fn lower(&self) -> &[f64] {
        &self.lower
    }

    /// Upper bounds; `+∞` where absent.
    #[must_use]
    pub fn upper(&self) -> &[f64] {
        &self.upper
    }
}

/// Whether the objective is minimized or maximized.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Sense {
    /// Minimize the objective.
    #[default]
    Minimize,
    /// Maximize the objective.
    Maximize,
}

impl Sense {
    /// `1.0` for minimization and `-1.0` for maximization.
    #[must_use]
    pub fn sign(self) -> f64 {
        match self {
            Self::Minimize => 1.0,
            Self::Maximize => -1.0,
        }
    }
}

/// A linear program in bounded form.
///
/// # Examples
///
/// ```
/// use jkopt::{Bounds, Csr, Problem};
///
/// // minimize -x0 - 2 x1  subject to  x0 + x1 <= 4,  x0, x1 >= 0
/// let a = Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, 1.0)])?;
/// let problem = Problem::minimize(
///     vec![-1.0, -2.0],
///     a,
///     Bounds::at_most(vec![4.0])?,
///     Bounds::nonnegative(2),
/// )?;
/// assert_eq!(problem.num_vars(), 2);
/// assert_eq!(problem.objective_value(&[0.0, 4.0]), -8.0);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct Problem {
    sense: Sense,
    objective: Vec<f64>,
    offset: f64,
    constraints: Csr<f64>,
    rows: Bounds,
    vars: Bounds,
}

/// Why a problem could not be built.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ProblemError {
    /// Two parts of the problem disagree on a dimension.
    DimensionMismatch {
        /// The part with the unexpected length.
        what: &'static str,
        /// The length required by the rest of the problem.
        expected: usize,
        /// The length that was supplied.
        found: usize,
    },
    /// A bound pair is NaN, inverted, or infinite on the wrong side.
    InvalidBounds {
        /// Position of the offending pair.
        index: usize,
        /// The supplied lower bound.
        lower: f64,
        /// The supplied upper bound.
        upper: f64,
    },
    /// An objective coefficient or the objective offset is NaN or infinite.
    NonFiniteObjective {
        /// Position of the coefficient, or `None` for the offset.
        index: Option<usize>,
    },
    /// A starting point holds a NaN or infinite entry.
    NonFiniteStart {
        /// The vector with the offending entry.
        what: &'static str,
        /// Position of the entry.
        index: usize,
    },
}

impl fmt::Display for ProblemError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::DimensionMismatch {
                what,
                expected,
                found,
            } => write!(f, "{what} have length {found}, expected {expected}"),
            Self::InvalidBounds {
                index,
                lower,
                upper,
            } => write!(f, "bounds [{lower}, {upper}] at index {index} are invalid"),
            Self::NonFiniteObjective { index: Some(index) } => {
                write!(f, "objective coefficient {index} is not finite")
            }
            Self::NonFiniteObjective { index: None } => {
                f.write_str("objective offset is not finite")
            }
            Self::NonFiniteStart { what, index } => {
                write!(f, "{what} entry {index} is not finite")
            }
        }
    }
}

impl std::error::Error for ProblemError {}

impl Problem {
    /// Builds a minimization problem.
    ///
    /// # Errors
    ///
    /// Returns [`ProblemError::DimensionMismatch`] when `objective` or `vars`
    /// does not have one entry per column of `constraints`, or `rows` does
    /// not have one entry per row, and [`ProblemError::NonFiniteObjective`]
    /// for a NaN or infinite coefficient.
    pub fn minimize(
        objective: Vec<f64>,
        constraints: Csr<f64>,
        rows: Bounds,
        vars: Bounds,
    ) -> Result<Self, ProblemError> {
        Self::new(Sense::Minimize, objective, constraints, rows, vars)
    }

    /// Builds a maximization problem.
    ///
    /// # Errors
    ///
    /// Fails under the same conditions as [`Problem::minimize`].
    pub fn maximize(
        objective: Vec<f64>,
        constraints: Csr<f64>,
        rows: Bounds,
        vars: Bounds,
    ) -> Result<Self, ProblemError> {
        Self::new(Sense::Maximize, objective, constraints, rows, vars)
    }

    fn new(
        sense: Sense,
        objective: Vec<f64>,
        constraints: Csr<f64>,
        rows: Bounds,
        vars: Bounds,
    ) -> Result<Self, ProblemError> {
        let mismatch = |what, expected, found| ProblemError::DimensionMismatch {
            what,
            expected,
            found,
        };
        if objective.len() != constraints.ncols() {
            return Err(mismatch(
                "objective coefficients",
                constraints.ncols(),
                objective.len(),
            ));
        }
        if vars.len() != constraints.ncols() {
            return Err(mismatch("variable bounds", constraints.ncols(), vars.len()));
        }
        if rows.len() != constraints.nrows() {
            return Err(mismatch("row bounds", constraints.nrows(), rows.len()));
        }
        if let Some(index) = objective.iter().position(|c| !c.is_finite()) {
            return Err(ProblemError::NonFiniteObjective { index: Some(index) });
        }
        Ok(Self {
            sense,
            objective,
            offset: 0.0,
            constraints,
            rows,
            vars,
        })
    }

    /// Sets the constant term added to the objective value.
    ///
    /// # Errors
    ///
    /// Returns [`ProblemError::NonFiniteObjective`] when `offset` is NaN or
    /// infinite.
    pub fn with_offset(mut self, offset: f64) -> Result<Self, ProblemError> {
        if !offset.is_finite() {
            return Err(ProblemError::NonFiniteObjective { index: None });
        }
        self.offset = offset;
        Ok(self)
    }

    /// Number of variables (columns).
    #[must_use]
    pub fn num_vars(&self) -> usize {
        self.constraints.ncols()
    }

    /// Number of constraint rows.
    #[must_use]
    pub fn num_rows(&self) -> usize {
        self.constraints.nrows()
    }

    /// Optimization direction.
    #[must_use]
    pub fn sense(&self) -> Sense {
        self.sense
    }

    /// Objective coefficients `c`, in the direction given by [`Problem::sense`].
    #[must_use]
    pub fn objective(&self) -> &[f64] {
        &self.objective
    }

    /// Constant objective term `c₀`.
    #[must_use]
    pub fn offset(&self) -> f64 {
        self.offset
    }

    /// The constraint matrix `A`.
    #[must_use]
    pub fn constraints(&self) -> &Csr<f64> {
        &self.constraints
    }

    /// Bounds on `A x`.
    #[must_use]
    pub fn row_bounds(&self) -> &Bounds {
        &self.rows
    }

    /// Bounds on `x`.
    #[must_use]
    pub fn var_bounds(&self) -> &Bounds {
        &self.vars
    }

    /// Replaces the objective coefficients.
    ///
    /// # Errors
    ///
    /// Returns [`ProblemError::DimensionMismatch`] when `objective` does not
    /// have one entry per variable and [`ProblemError::NonFiniteObjective`]
    /// for a NaN or infinite coefficient. The problem is unchanged on error.
    pub fn set_objective(&mut self, objective: Vec<f64>) -> Result<(), ProblemError> {
        if objective.len() != self.num_vars() {
            return Err(ProblemError::DimensionMismatch {
                what: "objective coefficients",
                expected: self.num_vars(),
                found: objective.len(),
            });
        }
        if let Some(index) = objective.iter().position(|c| !c.is_finite()) {
            return Err(ProblemError::NonFiniteObjective { index: Some(index) });
        }
        self.objective = objective;
        Ok(())
    }

    /// Replaces the bounds on `A x`.
    ///
    /// # Errors
    ///
    /// Returns [`ProblemError::DimensionMismatch`] when `rows` does not have
    /// one entry per row. The problem is unchanged on error.
    pub fn set_row_bounds(&mut self, rows: Bounds) -> Result<(), ProblemError> {
        if rows.len() != self.num_rows() {
            return Err(ProblemError::DimensionMismatch {
                what: "row bounds",
                expected: self.num_rows(),
                found: rows.len(),
            });
        }
        self.rows = rows;
        Ok(())
    }

    /// Replaces the bounds on `x`.
    ///
    /// # Errors
    ///
    /// Returns [`ProblemError::DimensionMismatch`] when `vars` does not have
    /// one entry per variable. The problem is unchanged on error.
    pub fn set_var_bounds(&mut self, vars: Bounds) -> Result<(), ProblemError> {
        if vars.len() != self.num_vars() {
            return Err(ProblemError::DimensionMismatch {
                what: "variable bounds",
                expected: self.num_vars(),
                found: vars.len(),
            });
        }
        self.vars = vars;
        Ok(())
    }

    /// Evaluates `cᵀx + c₀`.
    ///
    /// # Panics
    ///
    /// Panics if `x.len() != self.num_vars()`.
    #[must_use]
    pub fn objective_value(&self, x: &[f64]) -> f64 {
        assert_eq!(
            x.len(),
            self.num_vars(),
            "x must have one entry per variable"
        );
        self.offset
            + self
                .objective
                .iter()
                .zip(x)
                .map(|(c, x)| c * x)
                .sum::<f64>()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn matrix() -> Csr<f64> {
        Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, 1.0)]).unwrap()
    }

    #[test]
    fn bounds_reject_nan_inversion_and_wrong_sided_infinity() {
        assert!(Bounds::new(vec![f64::NAN], vec![1.0]).is_err());
        assert!(Bounds::new(vec![0.0], vec![f64::NAN]).is_err());
        assert!(Bounds::new(vec![f64::INFINITY], vec![f64::INFINITY]).is_err());
        assert!(Bounds::new(vec![f64::NEG_INFINITY], vec![f64::NEG_INFINITY]).is_err());
        assert!(Bounds::new(vec![f64::NEG_INFINITY], vec![f64::INFINITY]).is_ok());
        assert!(Bounds::equal_to(vec![f64::INFINITY]).is_err());
    }

    #[test]
    fn dimensions_are_checked_against_the_matrix() {
        let wrong_objective =
            Problem::minimize(vec![1.0], matrix(), Bounds::free(1), Bounds::nonnegative(2));
        assert_eq!(
            wrong_objective,
            Err(ProblemError::DimensionMismatch {
                what: "objective coefficients",
                expected: 2,
                found: 1
            })
        );
        let wrong_rows = Problem::minimize(
            vec![1.0, 1.0],
            matrix(),
            Bounds::free(2),
            Bounds::nonnegative(2),
        );
        assert!(matches!(
            wrong_rows,
            Err(ProblemError::DimensionMismatch {
                what: "row bounds",
                ..
            })
        ));
    }

    #[test]
    fn offset_enters_the_objective_value() {
        let problem = Problem::maximize(
            vec![1.0, 2.0],
            matrix(),
            Bounds::free(1),
            Bounds::nonnegative(2),
        )
        .unwrap()
        .with_offset(10.0)
        .unwrap();
        assert_eq!(problem.sense().sign(), -1.0);
        assert_eq!(problem.objective_value(&[1.0, 1.0]), 13.0);
        assert!(problem.with_offset(f64::NAN).is_err());
    }
}
