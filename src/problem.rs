//! The canonical problem model.
//!
//! Every solver in the crate consumes one shape, the bounded form used by
//! HiGHS and the PDLP family:
//!
//! ```text
//! minimize    ½xᵀQx + cᵀx + c₀
//! subject to  row_lower ≤ A x ≤ row_upper
//!             var_lower ≤   x ≤ var_upper
//!             (A x + b)[block] ∈ K for each cone block
//! ```
//!
//! An equality row has equal bounds and a one-sided row has an infinite bound
//! on the other side, so no reformulation is needed between a modeling format
//! such as MPS and the solver. The model is always held in `f64`; the working
//! precision of a solve is chosen separately.

use core::fmt;
use std::sync::Arc;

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

/// An affine second-order cone over consecutive constraint rows.
///
/// The selected coordinates of `A x`, plus `offset`, must lie in the Lorentz
/// cone: the first coordinate must be at least the Euclidean norm of the rest.
/// The selected rows must have free bounds.
#[derive(Debug, Clone, PartialEq)]
pub struct SecondOrderCone {
    first_row: usize,
    offset: Vec<f64>,
}

impl SecondOrderCone {
    /// Creates a cone over `first_row..first_row + offset.len()`.
    ///
    /// # Examples
    /// ```
    /// use jkopt::{Bounds, Csr, Problem, SecondOrderCone};
    /// // The cone (1, x) belongs to the Lorentz cone when |x| ≤ 1.
    /// let a = Csr::from_triplets(2, 1, [(1, 0, 1.0)])?;
    /// let unit_interval = Problem::minimize(vec![-1.0], a, Bounds::free(2), Bounds::free(1))?
    ///     .with_cones(vec![SecondOrderCone::new(0, vec![1.0, 0.0])?])?;
    /// assert_eq!(unit_interval.cones()[0].rows(), 0..2);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`ProblemError::InvalidCone`] if there are fewer than two
    /// coordinates, the row range overflows, or an offset is non-finite.
    pub fn new(first_row: usize, offset: Vec<f64>) -> Result<Self, ProblemError> {
        if offset.len() < 2
            || first_row.checked_add(offset.len()).is_none()
            || offset.iter().any(|value| !value.is_finite())
        {
            return Err(ProblemError::InvalidCone { first_row });
        }
        Ok(Self { first_row, offset })
    }

    /// The constraint row indices in this block, in cone coordinate order.
    #[must_use]
    pub fn rows(&self) -> core::ops::Range<usize> {
        self.first_row..self.first_row + self.offset.len()
    }

    /// The affine offset added to `A x` before testing cone membership.
    #[must_use]
    pub fn offset(&self) -> &[f64] {
        &self.offset
    }
}

/// A convex linear, quadratic, or second-order cone program in bounded form.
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
    // A session owns its updates. Unchanged vectors and sparse operators
    // are shared across clones, including at branch-and-bound nodes.
    sense: Sense,
    objective: Arc<[f64]>,
    offset: f64,
    constraints: Arc<Csr<f64>>,
    rows: Arc<Bounds>,
    vars: Arc<Bounds>,
    quadratic: Option<Arc<Csr<f64>>>,
    // A session shares the cone offsets until an insertion. Plain LPs
    // and QPs need no allocation for an empty list.
    cones: Option<Arc<Vec<SecondOrderCone>>>,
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
    /// The Hessian is not finite and symmetric or has a wrong-signed diagonal.
    InvalidQuadratic,
    /// A cone is malformed, overlaps another one, or covers invalid rows.
    InvalidCone {
        /// First row of the offending block.
        first_row: usize,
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
            Self::InvalidQuadratic => f.write_str("invalid symmetric Hessian for this objective"),
            Self::InvalidCone { first_row } => write!(f, "invalid cone at row {first_row}"),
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
            objective: objective.into(),
            offset: 0.0,
            constraints: Arc::new(constraints),
            rows: Arc::new(rows),
            vars: Arc::new(vars),
            quadratic: None,
            cones: None,
        })
    }

    /// Replaces the term `½xᵀQx` using a full symmetric Hessian.
    ///
    /// The caller must supply a positive semidefinite Hessian for minimization
    /// or a negative semidefinite one for maximization. This method checks
    /// shape, symmetry, finiteness, and diagonal signs.
    ///
    /// # Examples
    /// ```
    /// use jkopt::{Bounds, Csr, Problem};
    /// let a = Csr::from_triplets(0, 1, [])?;
    /// let q = Csr::from_triplets(1, 1, [(0, 0, 4.0)])?;
    /// let problem = Problem::minimize(vec![-2.0], a, Bounds::free(0), Bounds::free(1))?
    ///     .with_quadratic(q)?;
    /// assert_eq!(problem.objective_value(&[0.5]), -0.5);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`ProblemError::DimensionMismatch`] for an incompatible shape
    /// or [`ProblemError::InvalidQuadratic`] if a checked invariant fails.
    pub fn with_quadratic(mut self, hessian: Csr<f64>) -> Result<Self, ProblemError> {
        self.set_quadratic(hessian)?;
        Ok(self)
    }

    /// Replaces the Hessian in place. See [`Self::with_quadratic`] for
    /// the convexity requirements.
    ///
    /// # Errors
    /// Returns the same errors as [`Self::with_quadratic`], leaving the
    /// previous Hessian unchanged.
    pub fn set_quadratic(&mut self, hessian: Csr<f64>) -> Result<(), ProblemError> {
        for (what, found) in [
            ("Hessian rows", hessian.nrows()),
            ("Hessian columns", hessian.ncols()),
        ] {
            if found != self.num_vars() {
                return Err(ProblemError::DimensionMismatch {
                    what,
                    expected: self.num_vars(),
                    found,
                });
            }
        }
        let sign = self.sense.sign();

        for row in 0..hessian.nrows() {
            let row_index = u32::try_from(row).expect("CSR row");
            let (columns, values) = hessian.row(row);

            for (&column, &value) in columns.iter().zip(values) {
                let (other_columns, other_values) = hessian.row(column as usize);
                let other = other_columns
                    .binary_search(&row_index)
                    .map_or(0.0, |index| other_values[index]);

                if !value.is_finite()
                    || value - other != 0.0
                    || (column == row_index && sign * value < 0.0)
                {
                    return Err(ProblemError::InvalidQuadratic);
                }
            }
        }

        self.quadratic = (hessian.nnz() > 0).then(|| Arc::new(hessian));
        Ok(())
    }

    /// Replaces the affine cone constraints, ordering them by first row.
    ///
    /// # Errors
    /// Returns [`ProblemError::InvalidCone`] if a block overlaps another,
    /// extends beyond the matrix, or uses a row with a finite bound.
    pub fn with_cones(mut self, mut cones: Vec<SecondOrderCone>) -> Result<Self, ProblemError> {
        cones.sort_unstable_by_key(|cone| cone.first_row);
        check_cone_bounds(&cones, &self.rows)?;
        self.cones = (!cones.is_empty()).then(|| Arc::new(cones));
        Ok(self)
    }

    /// Inserts a cone in row order, checking only the new rows and neighbors.
    ///
    /// # Examples
    /// ```
    /// use jkopt::{Bounds, Csr, Problem, SecondOrderCone};
    /// let a = Csr::from_triplets(2, 1, [(1, 0, 1.)])?;
    /// let mut p = Problem::minimize(vec![1.], a, Bounds::free(2), Bounds::free(1))?;
    /// p.add_cone(SecondOrderCone::new(0, vec![1., 0.])?)?;
    /// p.set_offset(3.)?;
    /// p.set_quadratic(Csr::from_triplets(1, 1, [(0, 0, 2.)])?)?;
    /// assert_eq!(p.objective_value(&[1.]), 5.);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    /// Returns [`ProblemError::InvalidCone`] without modifying the problem
    /// if the block overlaps an existing cone or extends outside free rows.
    pub fn add_cone(&mut self, cone: SecondOrderCone) -> Result<(), ProblemError> {
        check_cone_bounds(std::slice::from_ref(&cone), &self.rows)?;
        let cones = self.cones();
        let i = cones.partition_point(|c| c.rows().end <= cone.first_row);

        if cones.get(i).is_some_and(|c| c.first_row < cone.rows().end) {
            return Err(ProblemError::InvalidCone {
                first_row: cone.first_row,
            });
        }
        Arc::make_mut(self.cones.get_or_insert_with(Arc::default)).insert(i, cone);
        Ok(())
    }

    /// The full symmetric Hessian in the objective's original sense, if any.
    #[must_use]
    pub fn quadratic(&self) -> Option<&Csr<f64>> {
        self.quadratic.as_deref()
    }

    /// Affine second-order cone blocks in constraint row order.
    #[must_use]
    pub fn cones(&self) -> &[SecondOrderCone] {
        self.cones.as_deref().map_or(&[], Vec::as_slice)
    }

    /// Sets the constant term added to the objective value.
    ///
    /// # Errors
    ///
    /// Returns [`ProblemError::NonFiniteObjective`] when `offset` is NaN or
    /// infinite.
    pub fn with_offset(mut self, offset: f64) -> Result<Self, ProblemError> {
        self.set_offset(offset)?;
        Ok(self)
    }

    /// Replaces the objective constant in place.
    ///
    /// # Errors
    /// Returns [`ProblemError::NonFiniteObjective`] for a nonfinite value
    /// and leaves the previous offset unchanged.
    pub fn set_offset(&mut self, offset: f64) -> Result<(), ProblemError> {
        if !offset.is_finite() {
            return Err(ProblemError::NonFiniteObjective { index: None });
        }
        self.offset = offset;
        Ok(())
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

    // Keep an identity for cached representations without extending
    // the lifetime of the matrix data.
    pub(crate) fn constraint_identity(&self) -> std::sync::Weak<Csr<f64>> {
        Arc::downgrade(&self.constraints)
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
        self.objective = objective.into();
        Ok(())
    }

    // Root cuts change only the linear rows. Preserve the objective,
    // offset, sense and variable bounds without cloning their storage.
    pub(crate) fn with_linear_rows(&self, constraints: Csr<f64>, rows: Bounds) -> Option<Self> {
        if self.quadratic.is_some()
            || !self.cones().is_empty()
            || constraints.ncols() != self.num_vars()
            || constraints.nrows() != rows.len()
        {
            return None;
        }
        Some(Self {
            constraints: Arc::new(constraints),
            rows: Arc::new(rows),
            ..self.clone()
        })
    }

    /// Replaces the bounds on `A x`.
    ///
    /// # Errors
    ///
    /// Returns [`ProblemError::DimensionMismatch`] when `rows` does not have
    /// one entry per row or [`ProblemError::InvalidCone`] when a cone row
    /// would acquire a finite bound. The problem is unchanged on error.
    pub fn set_row_bounds(&mut self, rows: Bounds) -> Result<(), ProblemError> {
        if rows.len() != self.num_rows() {
            return Err(ProblemError::DimensionMismatch {
                what: "row bounds",
                expected: self.num_rows(),
                found: rows.len(),
            });
        }
        check_cone_bounds(self.cones(), &rows)?;
        self.rows = Arc::new(rows);
        Ok(())
    }

    /// Replaces the bounds on `x`.
    ///
    /// # Errors
    ///
    /// Returns [`ProblemError::DimensionMismatch`] when `vars` does not have
    /// one entry per variable. The problem is unchanged on error.
    pub fn set_var_bounds(&mut self, vars: Bounds) -> Result<(), ProblemError> {
        self.replace_var_bounds(vars).map(drop)
    }

    // A tentative branch changes one interval. Keep the parent and
    // the previous child intact on invalid input.
    pub(crate) fn set_var_interval(&mut self, j: usize, lo: f64, hi: f64) -> Option<()> {
        let ordered = lo <= hi;

        if j >= self.num_vars() || !ordered || lo == f64::INFINITY || hi == f64::NEG_INFINITY {
            return None;
        }
        let vars = Arc::make_mut(&mut self.vars);
        vars.lower[j] = lo;
        vars.upper[j] = hi;
        Some(())
    }

    // A dive changes only already validated binary columns. Detach
    // the session from its parent on the first write. All subsequent
    // fixings and reversals share the two private bound vectors.
    pub(crate) fn update_binary_bounds(
        &mut self,
        columns: impl Iterator<Item = (usize, Option<bool>)>,
    ) {
        let vars = Arc::make_mut(&mut self.vars);

        for (j, bit) in columns {
            debug_assert!(matches!(vars.lower[j], 0. | 1.) && matches!(vars.upper[j], 0. | 1.));
            (vars.lower[j], vars.upper[j]) = match bit {
                Some(on) => (f64::from(on), f64::from(on)),
                None => (0., 1.),
            };
        }
    }

    /// Return the old storage for the next LP when no other session uses it.
    pub(crate) fn replace_var_bounds(
        &mut self,
        vars: Bounds,
    ) -> Result<(Vec<f64>, Vec<f64>), ProblemError> {
        if vars.len() != self.num_vars() {
            return Err(ProblemError::DimensionMismatch {
                what: "variable bounds",
                expected: self.num_vars(),
                found: vars.len(),
            });
        }
        // The first update detaches a session from its source. Tree
        // nodes can then replace the bounds in the same allocation.
        if let Some(current) = Arc::get_mut(&mut self.vars) {
            let Bounds { lower, upper } = std::mem::replace(current, vars);
            Ok((lower, upper))
        } else {
            self.vars = Arc::new(vars);
            Ok((Vec::new(), Vec::new()))
        }
    }

    /// Evaluates `½xᵀQx + cᵀx + c₀`.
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
        let mut value = crate::scalar::Dot::default();
        value.accumulate(1., self.offset);

        for (row, (&c, &v)) in self.objective.iter().zip(x).enumerate() {
            if let Some(q) = self.quadratic() {
                value.accumulate_scaled(0.5 * v, q.row_product(row, x));
            }
            value.accumulate(c, v);
        }
        value.value()
    }
}

fn check_cone_bounds(cones: &[SecondOrderCone], bounds: &Bounds) -> Result<(), ProblemError> {
    let mut end = 0;

    for cone in cones {
        let rows = cone.rows();

        if rows.start < end
            || rows.end > bounds.len()
            || bounds.lower()[rows.clone()].iter().any(|v| v.is_finite())
            || bounds.upper()[rows.clone()].iter().any(|v| v.is_finite())
        {
            return Err(ProblemError::InvalidCone {
                first_row: rows.start,
            });
        }
        end = rows.end;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cone_insertion_preserves_order_and_rejects_overlaps_transactionally() {
        let mut p = Problem::minimize(
            vec![1.],
            Csr::from_triplets(8, 1, []).unwrap(),
            Bounds::free(8),
            Bounds::free(1),
        )
        .unwrap();

        let cone = |i| SecondOrderCone::new(i, vec![1., 0.]).unwrap();

        for i in [6, 0, 2] {
            p.add_cone(cone(i)).unwrap();
        }

        for i in [0, 1, 3, 5, 7] {
            assert!(p.add_cone(cone(i)).is_err());
        }

        let mut copy = p.clone();
        assert_eq!(p.cones().as_ptr(), copy.cones().as_ptr());
        assert!(copy.add_cone(cone(1)).is_err());
        assert_eq!(p.cones().as_ptr(), copy.cones().as_ptr());
        copy.add_cone(cone(4)).unwrap();
        assert_eq!(copy.cones(), &[cone(0), cone(2), cone(4), cone(6)]);
        assert!(copy.with_cones(Vec::new()).unwrap().cones().is_empty());
        assert_eq!(p.cones(), &[cone(0), cone(2), cone(6)]);
    }

    fn matrix() -> Csr<f64> {
        Csr::from_triplets(1, 2, [(0, 0, 1.0), (0, 1, 1.0)]).unwrap()
    }

    #[test]
    fn cloned_problems_share_only_unchanged_vectors() {
        let p = Problem::minimize(
            vec![1., 2.],
            matrix(),
            Bounds::free(1),
            Bounds::nonnegative(2),
        )
        .unwrap();
        let mut branch = p.clone();
        assert_eq!(p.objective().as_ptr(), branch.objective().as_ptr());
        assert!(std::ptr::eq(p.row_bounds(), branch.row_bounds()));
        assert!(std::ptr::eq(p.var_bounds(), branch.var_bounds()));
        let (lo, hi) = branch.replace_var_bounds(Bounds::free(2)).unwrap();
        assert!(lo.is_empty() && hi.is_empty());
        assert!(std::ptr::eq(p.row_bounds(), branch.row_bounds()));
        let detached = std::ptr::from_ref(branch.var_bounds());
        let storage = branch.var_bounds().lower().as_ptr();
        let (lo, hi) = branch.replace_var_bounds(Bounds::nonnegative(2)).unwrap();
        assert_eq!(storage, lo.as_ptr());
        assert_eq!(lo, [f64::NEG_INFINITY; 2]);
        assert_eq!(hi, [f64::INFINITY; 2]);
        assert_eq!(std::ptr::from_ref(branch.var_bounds()), detached);
        branch.set_var_bounds(Bounds::free(2)).unwrap();
        branch
            .set_row_bounds(Bounds::equal_to(vec![3.]).unwrap())
            .unwrap();
        branch.set_objective(vec![2., 1.]).unwrap();
        assert_eq!(p.var_bounds(), &Bounds::nonnegative(2));
        assert_eq!(p.row_bounds(), &Bounds::free(1));
        assert_eq!(p.objective(), [1., 2.]);
        assert_eq!(branch.var_bounds(), &Bounds::free(2));
        assert_eq!(branch.row_bounds().lower(), [3.]);
        assert_eq!(branch.objective(), [2., 1.]);
    }

    #[test]
    fn revised_linear_rows_share_unchanged_columns() {
        let p = Problem::maximize(
            vec![1., 2.],
            matrix(),
            Bounds::free(1),
            Bounds::nonnegative(2),
        )
        .unwrap()
        .with_offset(-3.)
        .unwrap();

        let other = matrix().transpose();
        assert!(p.with_linear_rows(other, Bounds::free(2)).is_none());
        assert!(p.with_linear_rows(matrix(), Bounds::free(2)).is_none());
        let next = p
            .with_linear_rows(matrix(), Bounds::equal_to(vec![3.]).unwrap())
            .unwrap();
        assert_eq!(next.sense(), p.sense());
        assert_eq!(next.offset(), p.offset());
        assert_eq!(p.objective().as_ptr(), next.objective().as_ptr());
        assert!(std::ptr::eq(p.var_bounds(), next.var_bounds()));
        assert_eq!(p.row_bounds(), &Bounds::free(1));
        assert_eq!(next.row_bounds().lower(), [3.]);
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
