//! First derivatives of an optimal point with respect to the problem data.
//!
//! Near a unique, strictly complementary optimum the active bounds stay
//! active, and the free variables and active multipliers solve a square
//! linear system. Differentiating that system gives both directions:
//! a tangent solves it once, and its symmetry gives the adjoint the same cost.

use core::fmt;

use faer::sparse::Triplet;

use super::direct::Factorization;
use super::{Solution, Status};
use crate::problem::{Bounds, Problem};

/// Largest number of stored factor entries, 256 MiB.
const MAX_VALUES: usize = 32 * 1024 * 1024;
/// Shift that makes the equilibrated system quasi-definite.
const SHIFT: f64 = 1e-7;
const REFINEMENTS: usize = 60;
/// Largest relative residual of a derivative.
const ACCURACY: f64 = 1e-9;
/// Attempts to correct the active bounds read off the given solution.
const REPAIRS: usize = 10;
/// Relative distance from zero that separates an active bound from an
/// inactive one at the refined point.
const MARGIN: f64 = 1e-9;

/// A change of every number in a [`Problem`], or a gradient with respect to
/// them.
///
/// Matrix entries follow the order of [`Csr::values`](crate::Csr::values).
/// The constant objective term has no field, since it shifts only the
/// objective value.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct ProblemTangent {
    /// Objective coefficients.
    pub objective: Vec<f64>,
    /// Lower row bounds. Entries of absent bounds are ignored or zero.
    pub row_lower: Vec<f64>,
    /// Upper row bounds.
    pub row_upper: Vec<f64>,
    /// Lower variable bounds.
    pub var_lower: Vec<f64>,
    /// Upper variable bounds.
    pub var_upper: Vec<f64>,
    /// Stored entries of the constraint matrix.
    pub constraints: Vec<f64>,
    /// Stored entries of the Hessian, empty for a linear objective. Only the
    /// symmetric part of a change matters, and gradients are symmetric.
    pub quadratic: Vec<f64>,
}

impl ProblemTangent {
    /// No change to any number of `problem`.
    #[must_use]
    pub fn zeros(problem: &Problem) -> Self {
        let (rows, cols) = (problem.num_rows(), problem.num_vars());

        Self {
            objective: vec![0.0; cols],
            row_lower: vec![0.0; rows],
            row_upper: vec![0.0; rows],
            var_lower: vec![0.0; cols],
            var_upper: vec![0.0; cols],
            constraints: vec![0.0; problem.constraints().nnz()],
            quadratic: vec![0.0; problem.quadratic().map_or(0, |q| q.nnz())],
        }
    }
}

/// A change of an optimal point, or a gradient with respect to it.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct SolutionTangent {
    /// Primal values.
    pub x: Vec<f64>,
    /// Row multipliers, with the signs of [`Solution::y`].
    pub y: Vec<f64>,
    /// Objective value.
    pub objective: f64,
}

impl SolutionTangent {
    /// No change to a solution of `problem`.
    #[must_use]
    pub fn zeros(problem: &Problem) -> Self {
        Self {
            x: vec![0.0; problem.num_vars()],
            y: vec![0.0; problem.num_rows()],
            objective: 0.0,
        }
    }
}

/// Why a solution has no computable derivative.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SensitivityError {
    /// The solve did not end with [`Status::Optimal`].
    NotOptimal,
    /// The problem has second-order cones.
    Cones,
    /// A vector has the wrong length for the problem.
    DimensionMismatch {
        /// The vector with the unexpected length.
        what: &'static str,
        /// The length required by the problem.
        expected: usize,
        /// The length that was supplied.
        found: usize,
    },
    /// The row touches a bound with a zero multiplier. The solution has a
    /// kink there, with different derivatives on each side.
    DegenerateRow(usize),
    /// The variable touches a bound with a zero reduced cost.
    DegenerateVariable(usize),
    /// The primal point or the multipliers are not unique, or so nearly so
    /// that the derivative cannot be computed.
    NotUnique,
    /// The solution does not identify the active bounds. Solve to a tighter
    /// tolerance. A solution that is not unique can also fail this way.
    Inaccurate,
    /// The sparse factorization failed or exceeds its memory limit.
    Factorization,
    /// A derivative is not finite or could not be computed accurately.
    Numerical,
}

impl fmt::Display for SensitivityError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotOptimal => f.write_str("only an optimal solution has derivatives"),
            Self::Cones => f.write_str("derivatives of conic problems are not supported"),
            Self::DimensionMismatch {
                what,
                expected,
                found,
            } => write!(f, "{what} have length {found}, expected {expected}"),
            Self::DegenerateRow(row) => write!(f, "row {row} is degenerate"),
            Self::DegenerateVariable(var) => write!(f, "variable {var} is degenerate"),
            Self::NotUnique => f.write_str("the solution is not unique"),
            Self::Inaccurate => {
                f.write_str("the solution is too inaccurate to identify its active bounds")
            }
            Self::Factorization => f.write_str("the sensitivity system could not be factored"),
            Self::Numerical => f.write_str("the derivative is not finite or not accurate"),
        }
    }
}

impl std::error::Error for SensitivityError {}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Active {
    No,
    Lower,
    Upper,
}

/// Derivatives of one optimal solution of a linear or convex quadratic
/// program.
///
/// It works with a [`Solution`] from any method and device. The point is first
/// refined to near machine precision on its active bounds, so a moderate solver
/// tolerance does not limit the derivatives. One sparse factorization then
/// serves every product:
///
/// - [`jvp`](Self::jvp), forward mode, maps a change of the data to the change
///   of the solution.
/// - [`vjp`](Self::vjp), reverse mode, maps a gradient with respect to the
///   solution to the gradient with respect to all of the data.
///
/// # Examples
///
/// ```
/// use jkopt::{Bounds, Csr, Problem, ProblemTangent, Sensitivity, Settings};
/// use jkopt::{SolutionTangent, Solver};
///
/// // minimize x² + y²  subject to  x + y = 2
/// let lp = Problem::minimize(vec![0., 0.], Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)])?,
///     Bounds::equal_to(vec![2.])?, Bounds::free(2))?
///     .with_quadratic(Csr::from_triplets(2, 2, [(0, 0, 2.), (1, 1, 2.)])?)?;
/// let solution = Solver::new_auto(&lp, Settings::default())?.solve();
/// let mut sensitivity = Sensitivity::new(&lp, &solution)?;
///
/// // Raise the total by one unit: both variables grow by one half.
/// let mut change = ProblemTangent::zeros(&lp);
/// change.row_lower[0] = 1.;
/// change.row_upper[0] = 1.;
/// let moved = sensitivity.jvp(&change)?;
/// assert!((moved.x[0] - 0.5).abs() < 1e-9);
/// assert!((moved.objective - 2.).abs() < 1e-9);
///
/// // How does the first variable react to every cost?
/// let mut first = SolutionTangent::zeros(&lp);
/// first.x[0] = 1.;
/// let gradient = sensitivity.vjp(&first)?;
/// assert!((gradient.objective[0] + 0.25).abs() < 1e-9);
/// assert!((gradient.objective[1] - 0.25).abs() < 1e-9);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct Sensitivity {
    problem: Problem,
    x: Vec<f64>,
    y: Vec<f64>,
    // `c + Qx` at the refined point.
    slope: Vec<f64>,
    rows: Vec<Active>,
    vars: Vec<Active>,
    system: System,
}

impl Sensitivity {
    /// Refines `solution` on its active bounds and factors the system behind
    /// its derivatives.
    ///
    /// `problem` must be the one that was solved. Data updates made through a
    /// [`Solver`](crate::Solver) have to be applied to it first.
    ///
    /// # Errors
    ///
    /// Returns a [`SensitivityError`] when the solution is not optimal, unique
    /// and strictly complementary, when the problem has cones, or when the
    /// factorization fails. Redundant equality rows make the multipliers
    /// nonunique, so remove them first.
    pub fn new(problem: &Problem, solution: &Solution) -> Result<Self, SensitivityError> {
        if solution.status != Status::Optimal {
            return Err(SensitivityError::NotOptimal);
        }

        if !problem.cones().is_empty() {
            return Err(SensitivityError::Cones);
        }
        check("primal values", problem.num_vars(), &solution.x)?;
        check("row multipliers", problem.num_rows(), &solution.y)?;

        let measure = Measure::new(problem);
        let mut point = Point::new(problem, solution.x.clone(), solution.y.clone());
        let mut rows: Vec<_> = (0..problem.num_rows())
            .map(|i| measure.row(&point, i).guess())
            .collect();

        let mut vars: Vec<_> = (0..problem.num_vars())
            .map(|j| measure.var(&point, j).guess())
            .collect();

        // The optimality conditions at the refined point confirm the guess.
        // Otherwise they tell which bounds to exchange.
        for _ in 0..=REPAIRS {
            let mut system = System::new(problem, &rows, &vars)?;

            let regular = system.is_regular();
            point = system.refine_point(problem, point, &rows, &vars, regular)?;

            let mut degenerate = None;
            let mut wrong = false;

            for (i, side) in rows.iter_mut().enumerate() {
                match measure.row(&point, i).judge(*side) {
                    Verdict::Clear => {}
                    Verdict::Degenerate => {
                        degenerate.get_or_insert(SensitivityError::DegenerateRow(i));
                    }
                    Verdict::Wrong(other) => {
                        wrong = true;
                        *side = other;
                    }
                }
            }

            for (j, side) in vars.iter_mut().enumerate() {
                match measure.var(&point, j).judge(*side) {
                    Verdict::Clear => {}
                    Verdict::Degenerate => {
                        degenerate.get_or_insert(SensitivityError::DegenerateVariable(j));
                    }
                    Verdict::Wrong(other) => {
                        wrong = true;
                        *side = other;
                    }
                }
            }

            if wrong {
                continue;
            }

            if !regular {
                return Err(SensitivityError::NotUnique);
            }

            if let Some(error) = degenerate {
                return Err(error);
            }

            return Ok(Self {
                problem: problem.clone(),
                x: point.x,
                y: point.y,
                slope: point.slope,
                rows,
                vars,
                system,
            });
        }
        Err(SensitivityError::Inaccurate)
    }

    /// Forward mode: the first-order change of the solution when the data
    /// changes by `change`.
    ///
    /// Move both bounds of an equality row or a fixed variable together.
    ///
    /// # Errors
    ///
    /// Returns [`SensitivityError::DimensionMismatch`] when a vector does not
    /// fit the problem and [`SensitivityError::Numerical`] when the result is
    /// not finite or not accurate.
    pub fn jvp(&mut self, change: &ProblemTangent) -> Result<SolutionTangent, SensitivityError> {
        let shape = ProblemTangent::zeros(&self.problem);

        for (what, expected, found) in [
            (
                "objective coefficients",
                &shape.objective,
                &change.objective,
            ),
            ("lower row bounds", &shape.row_lower, &change.row_lower),
            ("upper row bounds", &shape.row_upper, &change.row_upper),
            ("lower variable bounds", &shape.var_lower, &change.var_lower),
            ("upper variable bounds", &shape.var_upper, &change.var_upper),
            (
                "constraint entries",
                &shape.constraints,
                &change.constraints,
            ),
            ("Hessian entries", &shape.quadratic, &change.quadratic),
        ] {
            check(what, expected.len(), found)?;
        }

        let a = self.problem.constraints();
        let side = |side, lower: f64, upper: f64| match side {
            Active::No => 0.0,
            Active::Lower => lower,
            Active::Upper => upper,
        };

        let mut dx: Vec<_> = (0..self.x.len())
            .map(|j| side(self.vars[j], change.var_lower[j], change.var_upper[j]))
            .collect();

        let mut gradient: Vec<_> = change.objective.iter().map(|c| -c).collect();
        let mut objective = dot(&change.objective, &self.x);

        if let Some(q) = self.problem.quadratic() {
            for (i, value) in gradient.iter_mut().enumerate() {
                *value -= q.row_dot(i, &dx);
            }

            for (k, (i, j)) in entries(q).enumerate() {
                let half = 0.5 * change.quadratic[k];
                gradient[i] -= half * self.x[j];
                gradient[j] -= half * self.x[i];
                objective += half * self.x[i] * self.x[j];
            }
        }

        let mut residual: Vec<_> = (0..self.y.len())
            .map(|i| {
                side(self.rows[i], change.row_lower[i], change.row_upper[i]) - a.row_dot(i, &dx)
            })
            .collect();

        for (k, (i, j)) in entries(a).enumerate() {
            gradient[j] += change.constraints[k] * self.y[i];
            residual[i] -= change.constraints[k] * self.x[j];
        }

        let (free, y) = self.system.solve(&gradient, &residual, ACCURACY)?;

        for (value, change) in dx.iter_mut().zip(free) {
            *value += change;
        }
        objective += dot(&self.slope, &dx);

        if !objective.is_finite() || dx.iter().chain(&y).any(|v| !v.is_finite()) {
            return Err(SensitivityError::Numerical);
        }

        Ok(SolutionTangent {
            x: dx,
            y,
            objective,
        })
    }

    /// Reverse mode: the gradient of a scalar with respect to the data, given
    /// its gradient `upstream` with respect to the solution.
    ///
    /// Only active bounds have a nonzero gradient. For an equality row or a
    /// fixed variable, the gradient of the common value is the sum of the
    /// gradients of both bounds.
    ///
    /// # Errors
    ///
    /// Fails under the same conditions as [`jvp`](Self::jvp).
    pub fn vjp(&mut self, upstream: &SolutionTangent) -> Result<ProblemTangent, SensitivityError> {
        check("primal values", self.x.len(), &upstream.x)?;
        check("row multipliers", self.y.len(), &upstream.y)?;

        let weight = upstream.objective;
        let dx: Vec<_> = upstream
            .x
            .iter()
            .zip(&self.slope)
            .map(|(x, slope)| x + weight * slope)
            .collect();

        // The system maps `(gradient, residual)` to `(dx, dy)`. Its matrix is
        // symmetric once the sign of the multipliers is flipped.
        let minus: Vec<_> = upstream.y.iter().map(|y| -y).collect();
        let (p, q) = self.system.solve(&dx, &minus, ACCURACY)?;
        let q: Vec<_> = q.iter().map(|q| -q).collect();

        let a = self.problem.constraints();
        let mut result = ProblemTangent::zeros(&self.problem);

        for (value, (p, x)) in result.objective.iter_mut().zip(p.iter().zip(&self.x)) {
            *value = weight * x - p;
        }

        for (i, &side) in self.rows.iter().enumerate() {
            match side {
                Active::No => {}
                Active::Lower => result.row_lower[i] = q[i],
                Active::Upper => result.row_upper[i] = q[i],
            }
        }

        let mut bound = dx;

        for (k, (i, j)) in entries(a).enumerate() {
            result.constraints[k] = self.y[i] * p[j] - q[i] * self.x[j];
            bound[j] -= a.values()[k] * q[i];
        }

        if let Some(hessian) = self.problem.quadratic() {
            for (k, (i, j)) in entries(hessian).enumerate() {
                let x = &self.x;
                result.quadratic[k] = 0.5 * (weight * x[i] * x[j] - p[i] * x[j] - p[j] * x[i]);
                bound[i] -= hessian.values()[k] * p[j];
            }
        }

        for (j, &side) in self.vars.iter().enumerate() {
            match side {
                Active::No => {}
                Active::Lower => result.var_lower[j] = bound[j],
                Active::Upper => result.var_upper[j] = bound[j],
            }
        }

        let finite = [
            &result.objective,
            &result.row_lower,
            &result.row_upper,
            &result.var_lower,
            &result.var_upper,
            &result.constraints,
            &result.quadratic,
        ]
        .into_iter()
        .flatten()
        .all(|v| v.is_finite());

        if !finite {
            return Err(SensitivityError::Numerical);
        }

        Ok(result)
    }
}

impl fmt::Debug for Sensitivity {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Sensitivity")
            .field("x", &self.x)
            .field("y", &self.y)
            .finish_non_exhaustive()
    }
}

fn check(what: &'static str, expected: usize, found: &[f64]) -> Result<(), SensitivityError> {
    if found.len() == expected {
        return Ok(());
    }
    Err(SensitivityError::DimensionMismatch {
        what,
        expected,
        found: found.len(),
    })
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// Row and column of every stored entry.
fn entries(matrix: &crate::Csr<f64>) -> impl Iterator<Item = (usize, usize)> {
    (0..matrix.nrows()).flat_map(|i| matrix.row(i).0.iter().map(move |&j| (i, j as usize)))
}

fn pick(bounds: &Bounds, index: usize, side: Active) -> Option<f64> {
    match side {
        Active::No => None,
        Active::Lower => Some(bounds.lower()[index]),
        Active::Upper => Some(bounds.upper()[index]),
    }
}

/// A primal-dual point with the products its optimality conditions need.
struct Point {
    x: Vec<f64>,
    y: Vec<f64>,
    activity: Vec<f64>,
    slope: Vec<f64>,
    reduced: Vec<f64>,
}

impl Point {
    fn new(problem: &Problem, x: Vec<f64>, y: Vec<f64>) -> Self {
        let a = problem.constraints();
        let mut slope = problem.objective().to_vec();

        if let Some(q) = problem.quadratic() {
            for (i, value) in slope.iter_mut().enumerate() {
                *value += q.row_dot(i, &x);
            }
        }

        let mut reduced = slope.clone();

        for (k, (i, j)) in entries(a).enumerate() {
            reduced[j] -= a.values()[k] * y[i];
        }

        let activity = (0..y.len()).map(|i| a.row_dot(i, &x)).collect();

        Self {
            x,
            y,
            activity,
            slope,
            reduced,
        }
    }
}

/// Scales that make slacks and multipliers comparable.
struct Measure<'a> {
    problem: &'a Problem,
    rows: Vec<f64>,
    cost: f64,
}

/// One row or variable: its two slacks and its minimization-form multiplier,
/// which is positive at a lower bound.
struct Pair {
    lower: f64,
    upper: f64,
    multiplier: f64,
    fixed: bool,
}

enum Verdict {
    Clear,
    Degenerate,
    /// The bound belongs on this side instead.
    Wrong(Active),
}

impl<'a> Measure<'a> {
    fn new(problem: &'a Problem) -> Self {
        let largest = |values: &[f64]| values.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let a = problem.constraints();

        Self {
            problem,
            rows: (0..a.nrows())
                .map(|i| {
                    Some(largest(a.row(i).1))
                        .filter(|&n| n > 0.0)
                        .unwrap_or(1.0)
                })
                .collect(),
            cost: 1.0 + largest(problem.objective()),
        }
    }

    fn pair(&self, bounds: &Bounds, index: usize, value: f64, scale: f64, dual: f64) -> Pair {
        let (lower, upper) = (bounds.lower()[index], bounds.upper()[index]);
        let slack = |distance: f64, bound: f64| {
            if bound.is_finite() {
                distance / (scale + bound.abs())
            } else {
                f64::INFINITY
            }
        };

        Pair {
            lower: slack(value - lower, lower),
            upper: slack(upper - value, upper),
            multiplier: self.problem.sense().sign() * dual * scale / self.cost,
            fixed: lower == upper,
        }
    }

    fn row(&self, point: &Point, i: usize) -> Pair {
        let bounds = self.problem.row_bounds();
        self.pair(bounds, i, point.activity[i], self.rows[i], point.y[i])
    }

    fn var(&self, point: &Point, j: usize) -> Pair {
        let bounds = self.problem.var_bounds();
        self.pair(bounds, j, point.x[j], 1.0, point.reduced[j])
    }
}

impl Pair {
    fn guess(&self) -> Active {
        let (side, slack) = if self.multiplier > 0.0 {
            (Active::Lower, self.lower)
        } else {
            (Active::Upper, self.upper)
        };

        if self.fixed || self.multiplier.abs() > slack {
            side
        } else {
            Active::No
        }
    }

    fn judge(&self, side: Active) -> Verdict {
        let (distance, other) = match side {
            _ if self.fixed => return Verdict::Clear,
            Active::No if self.lower < self.upper => (self.lower, Active::Lower),
            Active::No => (self.upper, Active::Upper),
            Active::Lower => (self.multiplier, Active::No),
            Active::Upper => (-self.multiplier, Active::No),
        };

        if distance > MARGIN {
            Verdict::Clear
        } else if distance >= -MARGIN {
            Verdict::Degenerate
        } else {
            Verdict::Wrong(other)
        }
    }
}

/// The symmetric matrix `[sQ Aᵀ; A 0]` over free variables and active rows,
/// where `s` is the sign of the minimization form.
struct System {
    sign: f64,
    free: Vec<usize>,
    active: Vec<usize>,
    // Equilibrated upper triangle.
    entries: Vec<(usize, usize, f64)>,
    scale: Vec<f64>,
    factor: Option<Factorization>,
}

impl System {
    fn new(problem: &Problem, rows: &[Active], vars: &[Active]) -> Result<Self, SensitivityError> {
        let sign = problem.sense().sign();
        let free: Vec<_> = (0..vars.len()).filter(|&j| vars[j] == Active::No).collect();
        let active: Vec<_> = (0..rows.len()).filter(|&i| rows[i] != Active::No).collect();

        let mut position = vec![usize::MAX; vars.len()];

        for (k, &j) in free.iter().enumerate() {
            position[j] = k;
        }

        let mut entries = vec![];

        if let Some(q) = problem.quadratic() {
            for (row, &j) in free.iter().enumerate() {
                let (columns, values) = q.row(j);

                for (&column, &value) in columns.iter().zip(values) {
                    let column = position[column as usize];

                    if column != usize::MAX && row <= column && value != 0.0 {
                        entries.push((row, column, sign * value));
                    }
                }
            }
        }

        for (k, &i) in active.iter().enumerate() {
            let (columns, values) = problem.constraints().row(i);

            for (&column, &value) in columns.iter().zip(values) {
                let column = position[column as usize];

                if column != usize::MAX && value != 0.0 {
                    entries.push((column, free.len() + k, value));
                }
            }
        }

        let size = free.len() + active.len();
        let scale = equilibrate(size, &mut entries);
        let mut shifted: Vec<_> = entries
            .iter()
            .map(|&(i, j, v)| Triplet::new(i, j, v))
            .collect();

        // The known pivot signs let the factorization replace a pivot lost to
        // cancellation. Refinement removes the effect.
        let signs: Vec<i8> = (0..size)
            .map(|k| if k < free.len() { 1 } else { -1 })
            .collect();

        for (k, &sign) in signs.iter().enumerate() {
            shifted.push(Triplet::new(k, k, f64::from(sign) * SHIFT));
        }

        let factor = if size == 0 {
            None
        } else {
            let factor = Factorization::with_fill_limit(size, &shifted, Some(&signs), MAX_VALUES)
                .map_err(|_| SensitivityError::Factorization)?;
            Some(factor)
        };

        Ok(Self {
            sign,
            free,
            active,
            entries,
            scale,
            factor,
        })
    }

    /// Subtracts the matrix times `x` from `y`.
    fn subtract(&self, x: &[f64], y: &mut [f64]) {
        for &(i, j, v) in &self.entries {
            y[i] -= v * x[j];

            if i != j {
                y[j] -= v * x[i];
            }
        }
    }

    /// Solves the equilibrated system by refinement on the shifted factor.
    /// Returns the solution and its residual relative to `rhs`.
    fn refine(&mut self, rhs: &[f64]) -> (Vec<f64>, f64) {
        let largest = |v: &[f64]| v.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        let size = largest(rhs);

        let mut best = vec![0.0; rhs.len()];

        if size == 0.0 {
            return (best, 0.0);
        }

        let mut error = f64::INFINITY;
        let mut x = best.clone();
        let mut step = rhs.to_vec();

        for _ in 0..REFINEMENTS {
            if let Some(factor) = &mut self.factor {
                factor.solve_in_place(&mut step);
            }

            for (x, step) in x.iter_mut().zip(&step) {
                *x += step;
            }
            step.copy_from_slice(rhs);
            self.subtract(&x, &mut step);
            let now = largest(&step) / size;

            // Also stops on NaN.
            if now.is_nan() || now >= error {
                break;
            }
            error = now;
            best.copy_from_slice(&x);

            if error <= 4.0 * f64::EPSILON {
                break;
            }
        }

        (best, error)
    }

    /// Recovers a known vector from its image. Refinement cannot recover a
    /// component in the null space, so a singular matrix fails.
    fn is_regular(&mut self) -> bool {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let known: Vec<_> = (0..self.scale.len())
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                (state >> 11) as f64 / (1_u64 << 52) as f64 - 1.0
            })
            .collect();

        let mut image = vec![0.0; known.len()];
        self.subtract(&known, &mut image);
        let (found, _) = self.refine(&image);
        // Subtraction negated the image.
        let error: f64 = known.iter().zip(found).map(|(a, b)| (a + b).powi(2)).sum();

        error.sqrt() < 1e-5
    }

    /// Moves `point` to the solution on its active bounds.
    fn refine_point(
        &mut self,
        problem: &Problem,
        point: Point,
        rows: &[Active],
        vars: &[Active],
        regular: bool,
    ) -> Result<Point, SensitivityError> {
        let Point { mut x, mut y, .. } = point;

        for (j, (value, &side)) in x.iter_mut().zip(vars).enumerate() {
            *value = pick(problem.var_bounds(), j, side).unwrap_or(*value);
        }

        for (value, &side) in y.iter_mut().zip(rows) {
            if side == Active::No {
                *value = 0.0;
            }
        }
        let mut point = Point::new(problem, x, y);

        // The second pass removes the rounding of the first.
        for _ in 0..2 {
            let gradient: Vec<_> = point.reduced.iter().map(|r| -r).collect();
            let residual: Vec<_> = rows
                .iter()
                .enumerate()
                .map(|(i, &side)| {
                    pick(problem.row_bounds(), i, side).map_or(0.0, |b| b - point.activity[i])
                })
                .collect();
            let (dx, dy) = self.solve(
                &gradient,
                &residual,
                if regular { ACCURACY } else { f64::INFINITY },
            )?;

            let add = |v: Vec<f64>, d: Vec<f64>| v.iter().zip(d).map(|(v, d)| v + d).collect();
            point = Point::new(problem, add(point.x, dx), add(point.y, dy));
        }

        Ok(point)
    }

    /// Solves `Q dx − Aᵀdy = gradient` on free variables and `A dx = residual`
    /// on active rows. Other entries of the result are zero.
    fn solve(
        &mut self,
        gradient: &[f64],
        residual: &[f64],
        accuracy: f64,
    ) -> Result<(Vec<f64>, Vec<f64>), SensitivityError> {
        let n = self.free.len();
        let rhs: Vec<_> = self
            .free
            .iter()
            .map(|&j| self.sign * gradient[j])
            .chain(self.active.iter().map(|&i| residual[i]))
            .zip(&self.scale)
            .map(|(v, s)| v * s)
            .collect();

        if rhs.iter().any(|v| !v.is_finite()) {
            return Err(SensitivityError::Numerical);
        }
        let (found, error) = self.refine(&rhs);

        if error.is_nan() || error > accuracy {
            return Err(SensitivityError::Numerical);
        }

        let mut dx = vec![0.0; gradient.len()];

        let mut dy = vec![0.0; residual.len()];

        for (k, &j) in self.free.iter().enumerate() {
            dx[j] = found[k] * self.scale[k];
        }

        for (k, &i) in self.active.iter().enumerate() {
            dy[i] = -self.sign * found[n + k] * self.scale[n + k];
        }
        Ok((dx, dy))
    }
}

/// Scales a symmetric matrix so that the largest entry of each row is near
/// one, and returns the scale of each row.
fn equilibrate(size: usize, entries: &mut [(usize, usize, f64)]) -> Vec<f64> {
    let mut scale = vec![1.0; size];

    for _ in 0..10 {
        let mut norm = vec![0.0_f64; size];

        for &(i, j, v) in entries.iter() {
            norm[i] = norm[i].max(v.abs());
            norm[j] = norm[j].max(v.abs());
        }

        for norm in &mut norm {
            *norm = if *norm > 0.0 {
                norm.sqrt().recip()
            } else {
                1.0
            };
        }

        for (i, j, v) in entries.iter_mut() {
            *v *= norm[*i] * norm[*j];
        }

        for (scale, norm) in scale.iter_mut().zip(norm) {
            *scale *= norm;
        }
    }

    scale
}
