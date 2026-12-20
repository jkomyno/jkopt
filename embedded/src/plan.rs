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

    fn validate(&self) -> Result<(), PlanError> {
        let row_limit = u32::try_from(Z).map_err(|_| PlanError::MalformedRows)?;
        let column_limit = u32::try_from(C).map_err(|_| PlanError::MalformedColumns)?;
        let mut previous_end = 0_u32;

        for row in 0..R {
            let end = *self.row_end.get(row).ok_or(PlanError::MalformedRows)?;

            if end < previous_end || end > row_limit {
                return Err(PlanError::MalformedRows);
            }

            let start = usize::try_from(previous_end).map_err(|_| PlanError::MalformedRows)?;
            let stop = usize::try_from(end).map_err(|_| PlanError::MalformedRows)?;
            let mut previous_column = None;

            for index in start..stop {
                let column = *self.column.get(index).ok_or(PlanError::MalformedColumns)?;

                if column >= column_limit {
                    return Err(PlanError::MalformedColumns);
                }

                if let Some(previous) = previous_column
                    && column <= previous
                {
                    return Err(PlanError::MalformedColumns);
                }

                previous_column = Some(column);
                let value = *self.value.get(index).ok_or(PlanError::MalformedRows)?;

                if value.validate().is_err() {
                    return Err(PlanError::NonFiniteCoefficient);
                }
            }

            previous_end = end;
        }

        if previous_end != row_limit {
            return Err(PlanError::MalformedRows);
        }

        Ok(())
    }

    fn value_at(&self, row: usize, column: usize) -> Result<S, PlanError> {
        let (start, end) = self.row_range(row)?;

        for index in start..end {
            let stored_column = *self.column.get(index).ok_or(PlanError::MalformedColumns)?;
            let stored_column =
                usize::try_from(stored_column).map_err(|_| PlanError::MalformedColumns)?;

            if stored_column == column {
                return Ok(*self.value.get(index).ok_or(PlanError::MalformedRows)?);
            }

            if stored_column > column {
                break;
            }
        }

        Ok(S::ZERO)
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
#[derive(Debug)]
pub struct Plan<S, const N: usize, const M: usize, const A: usize, const Q: usize, const B: usize> {
    constraints: Matrix<S, M, N, A>,
    transpose: Matrix<S, N, M, A>,
    quadratic: Matrix<S, N, N, Q>,
    cones: [Cone; B],
    primal_step: S,
    dual_step: S,
}

impl<S: Scalar, const N: usize, const M: usize, const A: usize, const Q: usize, const B: usize>
    Plan<S, N, M, A, Q, B>
{
    /// Validates raw sparse data and builds a static plan.
    ///
    /// # Errors
    ///
    /// Returns a [`PlanError`] when a compressed matrix is malformed or has a
    /// non-finite coefficient, when the stored Hessian is not symmetric, when
    /// a step is not finite and strictly positive, or when the cone blocks are
    /// not disjoint ordered blocks of at least two in-range rows.
    #[allow(clippy::too_many_arguments)]
    pub fn try_new(
        row_end: [u32; M],
        column: [u32; A],
        value: [S; A],
        quadratic_row_end: [u32; N],
        quadratic_column: [u32; Q],
        quadratic_value: [S; Q],
        cones: [Cone; B],
        primal_step: S,
        dual_step: S,
    ) -> Result<Self, PlanError> {
        let constraints = Matrix {
            row_end,
            column,
            value,
        };
        constraints.validate()?;
        let transpose = transpose_matrix(&constraints)?;
        let quadratic = Matrix {
            row_end: quadratic_row_end,
            column: quadratic_column,
            value: quadratic_value,
        };
        quadratic.validate()?;
        check_symmetric(&quadratic)?;

        validate_cones::<M, B>(&cones)?;

        let primal_step = validate_step(primal_step, PlanError::InvalidPrimalStep)?;
        let dual_step = validate_step(dual_step, PlanError::InvalidDualStep)?;

        Ok(Self {
            constraints,
            transpose,
            quadratic,
            cones,
            primal_step,
            dual_step,
        })
    }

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

fn validate_step<S: Scalar>(step: S, error: PlanError) -> Result<S, PlanError> {
    let step = step.validate().map_err(|_| error)?;

    if step > S::ZERO { Ok(step) } else { Err(error) }
}

fn validate_cones<const M: usize, const B: usize>(cones: &[Cone; B]) -> Result<(), PlanError> {
    let row_limit = u32::try_from(M).map_err(|_| PlanError::ConeOutOfRange)?;
    let mut previous_end = 0_u32;

    for cone in cones {
        if cone.len < 2 {
            return Err(PlanError::ConeTooShort);
        }

        let end = cone
            .first
            .checked_add(cone.len)
            .ok_or(PlanError::ConeOutOfRange)?;

        if cone.first >= row_limit || end > row_limit {
            return Err(PlanError::ConeOutOfRange);
        }

        if cone.first < previous_end {
            return Err(PlanError::OverlappingCone);
        }

        previous_end = end;
    }

    Ok(())
}

fn check_symmetric<S: Scalar, const N: usize, const Z: usize>(
    matrix: &Matrix<S, N, N, Z>,
) -> Result<(), PlanError> {
    for row in 0..N {
        let (start, end) = matrix.row_range(row)?;

        for index in start..end {
            let column = *matrix
                .column
                .get(index)
                .ok_or(PlanError::MalformedColumns)?;
            let column = usize::try_from(column).map_err(|_| PlanError::MalformedColumns)?;
            let value = *matrix.value.get(index).ok_or(PlanError::MalformedRows)?;
            let mirror = matrix.value_at(column, row)?;

            if value != mirror {
                return Err(PlanError::AsymmetricHessian);
            }
        }
    }

    Ok(())
}

fn transpose_matrix<S: Scalar, const R: usize, const C: usize, const Z: usize>(
    source: &Matrix<S, R, C, Z>,
) -> Result<Matrix<S, C, R, Z>, PlanError> {
    let mut counts = [0_u32; C];

    for index in 0..Z {
        let column = *source
            .column
            .get(index)
            .ok_or(PlanError::MalformedColumns)?;
        let column = usize::try_from(column).map_err(|_| PlanError::MalformedColumns)?;
        let count = counts.get_mut(column).ok_or(PlanError::MalformedColumns)?;
        *count = count.checked_add(1).ok_or(PlanError::MalformedRows)?;
    }

    let mut row_end = [0_u32; C];
    let mut running = 0_u32;

    for column in 0..C {
        let count = *counts.get(column).ok_or(PlanError::MalformedRows)?;
        running = running.checked_add(count).ok_or(PlanError::MalformedRows)?;
        *row_end.get_mut(column).ok_or(PlanError::MalformedRows)? = running;
    }

    let mut next = [0_u32; C];

    for column in 0..C {
        let start = if column == 0 {
            0
        } else {
            *row_end.get(column - 1).ok_or(PlanError::MalformedRows)?
        };
        *next.get_mut(column).ok_or(PlanError::MalformedRows)? = start;
    }

    let mut storage_column = [0_u32; Z];
    let mut storage_value = [S::ZERO; Z];
    let mut source_start = 0_u32;

    for row in 0..R {
        let source_end = *source.row_end.get(row).ok_or(PlanError::MalformedRows)?;
        let start = usize::try_from(source_start).map_err(|_| PlanError::MalformedRows)?;
        let stop = usize::try_from(source_end).map_err(|_| PlanError::MalformedRows)?;

        for index in start..stop {
            let column = *source
                .column
                .get(index)
                .ok_or(PlanError::MalformedColumns)?;
            let column = usize::try_from(column).map_err(|_| PlanError::MalformedColumns)?;
            let position = *next.get(column).ok_or(PlanError::MalformedRows)?;
            let position = usize::try_from(position).map_err(|_| PlanError::MalformedRows)?;
            let row_u32 = u32::try_from(row).map_err(|_| PlanError::MalformedRows)?;
            *storage_column
                .get_mut(position)
                .ok_or(PlanError::MalformedRows)? = row_u32;

            *storage_value
                .get_mut(position)
                .ok_or(PlanError::MalformedRows)? =
                *source.value.get(index).ok_or(PlanError::MalformedRows)?;

            let slot = next.get_mut(column).ok_or(PlanError::MalformedRows)?;
            *slot = position
                .checked_add(1)
                .ok_or(PlanError::MalformedRows)?
                .try_into()
                .map_err(|_| PlanError::MalformedRows)?;
        }

        source_start = source_end;
    }

    Ok(Matrix {
        row_end,
        column: storage_column,
        value: storage_value,
    })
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
