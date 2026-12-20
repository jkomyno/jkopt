//! Static problem data, plans, points, and fixed-size workspaces.

use core::fmt;

use crate::scalar::{ArithmeticError, Scalar};

/// One optional bound interval for a variable or row.
///
/// An absent bound is `None`, not an infinite sentinel.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interval<S> {
    /// The inclusive lower bound, if any.
    pub lower: Option<S>,
    /// The inclusive upper bound, if any.
    pub upper: Option<S>,
}

/// A fixed-size compressed sparse row matrix.
#[derive(Debug)]
pub struct Matrix<S, const R: usize, const C: usize, const Z: usize> {
    row_end: [u32; R],
    column: [u32; Z],
    value: [S; Z],
}

impl<S: Scalar, const R: usize, const C: usize, const Z: usize> Matrix<S, R, C, Z> {
    fn row_range(&self, row: usize) -> Result<(usize, usize), PlanError> {
        let end = *self.row_end.get(row).ok_or(PlanError::MalformedRows)?;
        let start = if row == 0 {
            0
        } else {
            *self.row_end.get(row - 1).ok_or(PlanError::MalformedRows)?
        };

        let start = usize::try_from(start).map_err(|_| PlanError::MalformedRows)?;
        let end = usize::try_from(end).map_err(|_| PlanError::MalformedRows)?;

        if start > end || end > Z {
            return Err(PlanError::MalformedRows);
        }

        Ok((start, end))
    }

    const fn layout_error(&self) -> Option<PlanError> {
        if Z > u32::MAX as usize || R > u32::MAX as usize {
            return Some(PlanError::MalformedRows);
        }

        if C > u32::MAX as usize {
            return Some(PlanError::MalformedColumns);
        }

        let mut start = 0;
        let mut row = 0;

        while row < R {
            let end = self.row_end[row];

            if end < start || end > Z as u32 {
                return Some(PlanError::MalformedRows);
            }

            let mut index = start as usize;

            while index < end as usize {
                let column = self.column[index];

                if column >= C as u32
                    || (index > start as usize && column <= self.column[index - 1])
                {
                    return Some(PlanError::MalformedColumns);
                }

                index += 1;
            }

            start = end;
            row += 1;
        }

        if start != Z as u32 {
            return Some(PlanError::MalformedRows);
        }

        None
    }

    // Only called on a validated layout, with row and column in range.
    const fn value_at(&self, row: usize, column: usize) -> S {
        let mut index = if row == 0 {
            0
        } else {
            self.row_end[row - 1] as usize
        };

        let end = self.row_end[row] as usize;

        while index < end {
            let stored = self.column[index] as usize;

            if stored == column {
                return self.value[index];
            }

            if stored > column {
                break;
            }

            index += 1;
        }

        S::ZERO
    }

    /// Computes one row dot product with a dense vector.
    ///
    /// Accumulation uses [`Scalar::Wide`] through [`Scalar::mac`].
    ///
    /// # Errors
    ///
    /// Returns [`ArithmeticError::InvalidValue`] for an out-of-range row or
    /// column, and checked arithmetic failures from the accumulation.
    pub fn row_dot(&self, row: usize, vector: &[S; C]) -> Result<S, ArithmeticError> {
        let (start, end) = self
            .row_range(row)
            .map_err(|_| ArithmeticError::InvalidValue)?;

        let mut accumulator = S::WIDE_ZERO;

        for index in start..end {
            let column = *self
                .column
                .get(index)
                .ok_or(ArithmeticError::InvalidValue)?;
            let column = usize::try_from(column).map_err(|_| ArithmeticError::InvalidValue)?;
            let coefficient = *self.value.get(index).ok_or(ArithmeticError::InvalidValue)?;
            let entry = *vector.get(column).ok_or(ArithmeticError::InvalidValue)?;
            accumulator = S::mac(accumulator, coefficient, entry)?;
        }

        S::narrow(accumulator)
    }
}

/// One Lorentz cone over a consecutive block of constraint rows.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Cone {
    /// The first row of the cone block.
    pub first: u32,
    /// The number of rows in the block; must be at least two.
    pub len: u32,
}

/// Why static problem data was rejected.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PlanError {
    /// Compressed row ends were not monotone, out of range, or did not cover
    /// all stored entries.
    MalformedRows,
    /// A stored column was out of range, repeated, or not strictly increasing.
    MalformedColumns,
    /// A stored matrix coefficient was NaN or infinite.
    NonFiniteCoefficient,
    /// The stored Hessian was not symmetric across all entries.
    AsymmetricHessian,
    /// The primal step was zero, negative, or non-finite.
    InvalidPrimalStep,
    /// The dual step was zero, negative, or non-finite.
    InvalidDualStep,
    /// A cone block had fewer than two rows.
    ConeTooShort,
    /// A cone block extended outside the constraint rows.
    ConeOutOfRange,
    /// A cone block overlapped or preceded an earlier block.
    OverlappingCone,
}

impl fmt::Display for PlanError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        let message = match self {
            Self::MalformedRows => "malformed compressed row ends",
            Self::MalformedColumns => "malformed matrix columns",
            Self::NonFiniteCoefficient => "non-finite matrix coefficient",
            Self::AsymmetricHessian => "asymmetric Hessian",
            Self::InvalidPrimalStep => "invalid primal step",
            Self::InvalidDualStep => "invalid dual step",
            Self::ConeTooShort => "cone block shorter than two rows",
            Self::ConeOutOfRange => "cone block outside constraint rows",
            Self::OverlappingCone => "overlapping or unordered cone blocks",
        };

        formatter.write_str(message)
    }
}

impl core::error::Error for PlanError {}

/// Validated static cone-program data for a fixed embedded kernel.
///
/// Use [`Plan::try_new`] for generic code. For `f32` and `f64`, use
/// `try_new_const` with an explicit plan type to check the data and build
/// the transpose at compile time. Borrow the resulting `static` in [`crate::Mcu`].
/// The caller is responsible for a positive semidefinite Hessian and stable steps.
///
/// # Examples
///
/// ```
/// use jkopt_embedded::{Mcu, Plan, Workspace};
///
/// // Two variables, one row x + y, diagonal Hessian 2I, no cones.
/// type Qp = Plan<f32, 2, 1, 2, 2, 0>;
/// static PLAN: Qp = match Qp::try_new_const(
///     [2], [0, 1], [1.0, 1.0],
///     [1, 2], [0, 1], [2.0, 2.0],
///     [], 0.25, 0.25,
/// ) {
///     Ok(plan) => plan,
///     Err(_) => panic!("invalid static QP"),
/// };
///
/// let mut work = Workspace::new();
/// let kernel = Mcu::<_, 2, 1, 2, 2, 0, 100>::new(&PLAN, &mut work);
/// ```
#[derive(Debug)]
pub struct Plan<S, const N: usize, const M: usize, const A: usize, const Q: usize, const B: usize> {
    constraints: Matrix<S, M, N, A>,
    transpose: Matrix<S, N, M, A>,
    quadratic: Matrix<S, N, N, Q>,
    cones: [Cone; B],
    primal_step: S,
    dual_step: S,
}

// Scalar trait methods and comparisons cannot be called generically in
// const functions. Use the same constructor with native float operations
// for static plans, and Scalar validation for the generic runtime API.
macro_rules! plan_constructor {
    ($word:ty, $finite:path, $($signature:tt)+) => {
        /// Validates the matrices, cone blocks and steps and builds the transpose.
        ///
        /// Each matrix uses cumulative row ends (omit the initial zero),
        /// strictly increasing zero-based columns per row and matching values.
        /// Supply both triangles of the symmetric Hessian. See [`Plan`] for a
        /// static initializer.
        ///
        /// # Errors
        ///
        /// Returns [`PlanError`] for malformed rows or columns, non-finite
        /// coefficients, an asymmetric Hessian, invalid cone blocks or steps
        /// that are non-finite or non-positive.
        #[allow(clippy::too_many_arguments)]
        pub $($signature)+(
            row_end: [u32; M],
            column: [u32; A],
            value: [$word; A],
            quadratic_row_end: [u32; N],
            quadratic_column: [u32; Q],
            quadratic_value: [$word; Q],
            cones: [Cone; B],
            primal_step: $word,
            dual_step: $word,
        ) -> Result<Self, PlanError> {
            let constraints = Matrix { row_end, column, value };
            let quadratic = Matrix {
                row_end: quadratic_row_end,
                column: quadratic_column,
                value: quadratic_value,
            };

            if let Some(error) = constraints.layout_error() {
                return Err(error);
            }

            let mut index = 0;

            while index < A {
                if !$finite(constraints.value[index]) {
                    return Err(PlanError::NonFiniteCoefficient);
                }

                index += 1;
            }

            if let Some(error) = quadratic.layout_error() {
                return Err(error);
            }

            let mut row = 0;
            let mut index = 0;

            while row < N {
                while index < quadratic.row_end[row] as usize {
                    let value = quadratic.value[index];
                    let column = quadratic.column[index] as usize;
                    let mirror = quadratic.value_at(column, row);

                    if !$finite(value) || !$finite(mirror) {
                        return Err(PlanError::NonFiniteCoefficient);
                    }

                    if value != mirror {
                        return Err(PlanError::AsymmetricHessian);
                    }

                    index += 1;
                }

                row += 1;
            }

            if let Some(error) = cone_error::<M, B>(&cones) {
                return Err(error);
            }

            if !$finite(primal_step) || primal_step <= <$word>::ZERO {
                return Err(PlanError::InvalidPrimalStep);
            }

            if !$finite(dual_step) || dual_step <= <$word>::ZERO {
                return Err(PlanError::InvalidDualStep);
            }

            Ok(Self {
                transpose: transpose_matrix(&constraints),
                constraints,
                quadratic,
                cones,
                primal_step,
                dual_step,
            })
        }
    };
}

impl<const N: usize, const M: usize, const A: usize, const Q: usize, const B: usize>
    Plan<f32, N, M, A, Q, B>
{
    plan_constructor!(f32, f32::is_finite, const fn try_new_const);
}

impl<const N: usize, const M: usize, const A: usize, const Q: usize, const B: usize>
    Plan<f64, N, M, A, Q, B>
{
    plan_constructor!(f64, f64::is_finite, const fn try_new_const);
}

fn finite<S: Scalar>(value: S) -> bool {
    value.validate().is_ok()
}

impl<S: Scalar, const N: usize, const M: usize, const A: usize, const Q: usize, const B: usize>
    Plan<S, N, M, A, Q, B>
{
    plan_constructor!(S, finite, fn try_new);

    /// Returns the cone blocks in plan order.
    pub fn cones(&self) -> &[Cone] {
        &self.cones
    }

    /// Returns the primal step size.
    pub fn primal_step(&self) -> S {
        self.primal_step
    }

    /// Returns the dual step size.
    pub fn dual_step(&self) -> S {
        self.dual_step
    }

    pub(crate) fn constraint_activity(&self, row: usize, x: &[S; N]) -> Result<S, ArithmeticError> {
        self.constraints.row_dot(row, x)
    }

    pub(crate) fn transpose_activity(
        &self,
        variable: usize,
        y: &[S; M],
    ) -> Result<S, ArithmeticError> {
        self.transpose.row_dot(variable, y)
    }

    pub(crate) fn hessian_activity(
        &self,
        variable: usize,
        x: &[S; N],
    ) -> Result<S, ArithmeticError> {
        self.quadratic.row_dot(variable, x)
    }

    pub(crate) fn gradient(
        &self,
        objective: &[S; N],
        x: &[S; N],
        y: &[S; M],
        variable: usize,
    ) -> Result<S, ArithmeticError> {
        let coefficient = *objective
            .get(variable)
            .ok_or(ArithmeticError::InvalidValue)?;

        let curvature = self.hessian_activity(variable, x)?;
        let coupling = self.transpose_activity(variable, y)?;

        coefficient.add(curvature)?.sub(coupling)
    }
}

const fn cone_error<const M: usize, const B: usize>(cones: &[Cone; B]) -> Option<PlanError> {
    let mut previous_end = 0;
    let mut index = 0;

    while index < B {
        let cone = cones[index];

        if cone.len < 2 {
            return Some(PlanError::ConeTooShort);
        }

        let Some(end) = cone.first.checked_add(cone.len) else {
            return Some(PlanError::ConeOutOfRange);
        };

        if end > M as u32 {
            return Some(PlanError::ConeOutOfRange);
        }

        if cone.first < previous_end {
            return Some(PlanError::OverlappingCone);
        }

        previous_end = end;
        index += 1;
    }

    None
}

// The validated CSR layout guarantees all indices and prefix sums fit in
// u32 and usize. Each source row contributes at most once per column.
const fn transpose_matrix<S: Scalar, const R: usize, const C: usize, const Z: usize>(
    source: &Matrix<S, R, C, Z>,
) -> Matrix<S, C, R, Z> {
    let mut transpose = Matrix {
        row_end: [0; C],
        column: [0; Z],
        value: [S::ZERO; Z],
    };

    let mut index = 0;

    while index < Z {
        transpose.row_end[source.column[index] as usize] += 1;
        index += 1;
    }

    // Turn counts into write cursors. Inserting the entries advances
    // each cursor from its row start to the final exclusive row end.
    let mut offset = 0;
    let mut column = 0;

    while column < C {
        let count = transpose.row_end[column];
        transpose.row_end[column] = offset;
        offset += count;
        column += 1;
    }

    let mut row = 0;
    let mut index = 0;

    while row < R {
        while index < source.row_end[row] as usize {
            let column = source.column[index] as usize;
            let position = transpose.row_end[column] as usize;
            transpose.column[position] = row as u32;
            transpose.value[position] = source.value[index];
            transpose.row_end[column] += 1;
            index += 1;
        }

        row += 1;
    }

    transpose
}

/// Problem vectors and bounds passed to a kernel run.
#[derive(Debug)]
pub struct Inputs<'a, S, const N: usize, const M: usize> {
    /// Linear objective coefficients.
    pub objective: &'a [S; N],
    /// Variable bounds.
    pub variables: &'a [Interval<S>; N],
    /// Row bounds for box rows; cone rows ignore these bounds.
    pub rows: &'a [Interval<S>; M],
    /// Cone offsets, ignored on box rows.
    pub cone_offset: &'a [S; M],
}

/// A primal-dual point.
#[derive(Debug, PartialEq)]
pub struct Point<S, const N: usize, const M: usize> {
    /// Primal variables.
    pub x: [S; N],
    /// Dual row variables.
    pub y: [S; M],
}

/// Fixed-size scratch space reused between kernel runs.
#[derive(Debug)]
pub struct Workspace<S, const N: usize, const M: usize> {
    pub(crate) current: Point<S, N, M>,
    pub(crate) extrapolated: [S; N],
    pub(crate) activity: [S; M],
}

impl<S: Scalar, const N: usize, const M: usize> Workspace<S, N, M> {
    /// Creates a zero-initialized workspace.
    pub const fn new() -> Self {
        Self {
            current: Point {
                x: [S::ZERO; N],
                y: [S::ZERO; M],
            },
            extrapolated: [S::ZERO; N],
            activity: [S::ZERO; M],
        }
    }
}

impl<S: Scalar, const N: usize, const M: usize> Default for Workspace<S, N, M> {
    fn default() -> Self {
        Self::new()
    }
}

/// Persistent session state holding warm starts and the certified point.
#[derive(Debug)]
pub struct State<S, const N: usize, const M: usize> {
    pub(crate) warm: Point<S, N, M>,
    pub(crate) candidate: Point<S, N, M>,
    pub(crate) certified: Point<S, N, M>,
    pub(crate) certified_valid: bool,
}

impl<S: Scalar, const N: usize, const M: usize> State<S, N, M> {
    /// Creates a zero-initialized state with no certified point.
    pub const fn new() -> Self {
        Self {
            warm: Point {
                x: [S::ZERO; N],
                y: [S::ZERO; M],
            },
            candidate: Point {
                x: [S::ZERO; N],
                y: [S::ZERO; M],
            },
            certified: Point {
                x: [S::ZERO; N],
                y: [S::ZERO; M],
            },
            certified_valid: false,
        }
    }

    /// Returns the last accepted point, if any.
    pub fn certified(&self) -> Option<&Point<S, N, M>> {
        if self.certified_valid {
            Some(&self.certified)
        } else {
            None
        }
    }
}

impl<S: Scalar, const N: usize, const M: usize> Default for State<S, N, M> {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn valid_lp() -> Plan<f32, 2, 2, 4, 0, 0> {
        Plan::try_new(
            [2, 4],
            [0, 1, 0, 1],
            [1.0, 1.0, 1.0, 3.0],
            [0, 0],
            [],
            [],
            [],
            0.2,
            0.2,
        )
        .expect("valid linear plan")
    }

    #[test]
    fn valid_plan_exposes_cones_and_steps() {
        let plan = valid_lp();
        assert!(plan.cones().is_empty());
        assert_eq!(plan.primal_step(), 0.2);
        assert_eq!(plan.dual_step(), 0.2);
    }

    #[test]
    fn malformed_constraint_rows_are_rejected() {
        let decreasing = Plan::<f32, 2, 2, 4, 0, 0>::try_new(
            [2, 1],
            [0, 1, 0, 1],
            [1.0, 1.0, 1.0, 3.0],
            [0, 0],
            [],
            [],
            [],
            0.2,
            0.2,
        );
        assert_eq!(decreasing.err(), Some(PlanError::MalformedRows));

        let short = Plan::<f32, 2, 2, 4, 0, 0>::try_new(
            [2, 3],
            [0, 1, 0, 1],
            [1.0, 1.0, 1.0, 3.0],
            [0, 0],
            [],
            [],
            [],
            0.2,
            0.2,
        );
        assert_eq!(short.err(), Some(PlanError::MalformedRows));
    }

    #[test]
    fn malformed_constraint_columns_are_rejected() {
        let out_of_range = Plan::<f32, 2, 2, 4, 0, 0>::try_new(
            [2, 4],
            [0, 2, 0, 1],
            [1.0, 1.0, 1.0, 3.0],
            [0, 0],
            [],
            [],
            [],
            0.2,
            0.2,
        );
        assert_eq!(out_of_range.err(), Some(PlanError::MalformedColumns));

        let repeated = Plan::<f32, 2, 2, 4, 0, 0>::try_new(
            [2, 4],
            [0, 0, 0, 1],
            [1.0, 1.0, 1.0, 3.0],
            [0, 0],
            [],
            [],
            [],
            0.2,
            0.2,
        );
        assert_eq!(repeated.err(), Some(PlanError::MalformedColumns));
    }

    #[test]
    fn non_finite_coefficients_are_rejected() {
        let constraint = Plan::<f32, 2, 2, 4, 0, 0>::try_new(
            [2, 4],
            [0, 1, 0, 1],
            [1.0, f32::NAN, 1.0, 3.0],
            [0, 0],
            [],
            [],
            [],
            0.2,
            0.2,
        );
        assert_eq!(constraint.err(), Some(PlanError::NonFiniteCoefficient));

        let hessian = Plan::<f32, 2, 2, 4, 2, 0>::try_new(
            [2, 4],
            [0, 1, 0, 1],
            [1.0, 1.0, 1.0, 3.0],
            [1, 2],
            [0, 1],
            [2.0, f32::INFINITY],
            [],
            0.2,
            0.2,
        );
        assert_eq!(hessian.err(), Some(PlanError::NonFiniteCoefficient));
    }

    #[test]
    fn asymmetric_hessians_are_rejected() {
        let plan = Plan::<f32, 2, 2, 4, 1, 0>::try_new(
            [2, 4],
            [0, 1, 0, 1],
            [1.0, 1.0, 1.0, 3.0],
            [1, 1],
            [1],
            [2.0],
            [],
            0.2,
            0.2,
        );
        assert_eq!(plan.err(), Some(PlanError::AsymmetricHessian));

        let symmetric = Plan::<f32, 2, 2, 4, 4, 0>::try_new(
            [2, 4],
            [0, 1, 0, 1],
            [1.0, 1.0, 1.0, 3.0],
            [2, 4],
            [0, 1, 0, 1],
            [2.0, 1.0, 1.0, 2.0],
            [],
            0.2,
            0.2,
        );
        assert!(symmetric.is_ok());
    }

    #[test]
    fn invalid_steps_are_rejected() {
        let zero_primal = Plan::<f32, 2, 2, 4, 0, 0>::try_new(
            [2, 4],
            [0, 1, 0, 1],
            [1.0, 1.0, 1.0, 3.0],
            [0, 0],
            [],
            [],
            [],
            0.0,
            0.2,
        );
        assert_eq!(zero_primal.err(), Some(PlanError::InvalidPrimalStep));

        let negative_primal = Plan::<f32, 2, 2, 4, 0, 0>::try_new(
            [2, 4],
            [0, 1, 0, 1],
            [1.0, 1.0, 1.0, 3.0],
            [0, 0],
            [],
            [],
            [],
            -0.1,
            0.2,
        );
        assert_eq!(negative_primal.err(), Some(PlanError::InvalidPrimalStep));

        let nan_dual = Plan::<f32, 2, 2, 4, 0, 0>::try_new(
            [2, 4],
            [0, 1, 0, 1],
            [1.0, 1.0, 1.0, 3.0],
            [0, 0],
            [],
            [],
            [],
            0.2,
            f32::NAN,
        );
        assert_eq!(nan_dual.err(), Some(PlanError::InvalidDualStep));

        let infinite_dual = Plan::<f32, 2, 2, 4, 0, 0>::try_new(
            [2, 4],
            [0, 1, 0, 1],
            [1.0, 1.0, 1.0, 3.0],
            [0, 0],
            [],
            [],
            [],
            0.2,
            f32::INFINITY,
        );
        assert_eq!(infinite_dual.err(), Some(PlanError::InvalidDualStep));
    }

    #[test]
    fn invalid_cones_are_rejected() {
        let empty_columns = [0_u32; 0];
        let empty_values = [0.0_f32; 0];
        let short = Plan::<f32, 1, 3, 0, 0, 1>::try_new(
            [0, 0, 0],
            empty_columns,
            empty_values,
            [0],
            [],
            [],
            [Cone { first: 0, len: 1 }],
            0.2,
            0.2,
        );
        assert_eq!(short.err(), Some(PlanError::ConeTooShort));

        let outside = Plan::<f32, 1, 3, 0, 0, 1>::try_new(
            [0, 0, 0],
            empty_columns,
            empty_values,
            [0],
            [],
            [],
            [Cone { first: 2, len: 2 }],
            0.2,
            0.2,
        );
        assert_eq!(outside.err(), Some(PlanError::ConeOutOfRange));

        let overlapping = Plan::<f32, 1, 3, 0, 0, 2>::try_new(
            [0, 0, 0],
            empty_columns,
            empty_values,
            [0],
            [],
            [],
            [Cone { first: 0, len: 2 }, Cone { first: 1, len: 2 }],
            0.2,
            0.2,
        );
        assert_eq!(overlapping.err(), Some(PlanError::OverlappingCone));
    }
}
