//! Quasi-Newton minimization with SQP for constrained problems.

#![forbid(unsafe_code)]

mod active;
mod funnel;
mod lbfgs;
pub(crate) mod lifting;
mod newton;
mod scp;
mod sparse;

use core::fmt;
use core::time::Duration;
use lifting::Lifting;
#[cfg(not(target_family = "wasm"))]
use std::time::Instant;
#[cfg(target_family = "wasm")]
use web_time::Instant;

use crate::{
    Bounds, Control, Csr, Problem, Progress, Settings, Solution, Solver, SparseError, Status,
};

/// Smooth objective and optional nonlinear rows for [`solve_nlp`].
///
/// Both callbacks receive the same variable ordering. The bounds passed to
/// [`solve_nlp`] determine the lengths of the output slices. For a problem
/// without rows, ignore the empty row slice and leave the Jacobian empty.
pub trait Nlp {
    /// Return the objective and write every constraint value into `rows`.
    /// Nonfinite trial values cause backtracking.
    fn values(&self, x: &[f64], rows: &mut [f64]) -> f64;

    /// Write every component of the objective gradient and append nonzero
    /// Jacobian entries as zero-based `(row, variable, derivative)` triplets.
    /// The vector starts empty. Repeated entries are summed.
    fn derivatives(&self, x: &[f64], gradient: &mut [f64], jacobian: &mut Vec<(usize, usize, f64)>);
}

/// How a local constrained solve decides whether to accept a trial point.
///
/// Use with [`solve_nlp_with_globalization`],
/// [`crate::trajectory::Trajectory::solve_with_globalization`] or
/// [`crate::flight::Controller::with_globalization`]. Models without
/// nonlinear rows retain their existing bound-constrained solver.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum SqpGlobalization {
    /// Combine the objective and absolute row violations in a merit function.
    #[default]
    Merit,
    /// Limit total row violation by a narrowing funnel. An inconsistent
    /// linearization can trigger a phase that only seeks feasibility.
    Funnel,
}

/// Options for [`solve_nlp`]. Both tolerances must be finite and positive.
#[derive(Debug, Clone, PartialEq)]
pub struct SqpSettings {
    /// Absolute KKT tolerance, defaulting to 1e-6.
    pub tolerance: f64,
    /// Stop when each accepted displacement is at most this value times
    /// one plus the magnitude of its starting coordinate. Defaults to 1e-10.
    pub step_tolerance: f64,
    /// Maximum number of accepted steps, defaulting to 100.
    pub iteration_limit: u64,
    /// Wall-clock budget shared by the search and all QPs. Defaults to none.
    pub time_limit: Option<Duration>,
    /// Optional cancellation handle. Progress counts accepted SQP steps.
    pub control: Option<Control>,
}

impl Default for SqpSettings {
    fn default() -> Self {
        Self {
            tolerance: 1e-6,
            step_tolerance: 1e-10,
            iteration_limit: 100,
            time_limit: None,
            control: None,
        }
    }
}

/// Why [`solve_nlp`] stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SqpStatus {
    /// First-order KKT conditions hold to tolerance. A local minimum is not guaranteed.
    Converged,
    /// The step is too small to continue and the KKT check failed.
    StepTooSmall,
    /// No descent direction or acceptable Armijo step was found.
    LineSearchFailed,
    /// The QP solver stopped without a usable direction.
    SubproblemFailed(Status),
    /// The accepted step budget was exhausted.
    IterationLimit,
    /// The wall-clock budget expired.
    TimeLimit,
    /// The caller cancelled the search.
    Interrupted,
}

/// Last accepted point (or projected starting point) from [`solve_nlp`].
#[derive(Debug, Clone, PartialEq)]
pub struct SqpSolution {
    /// Reason for termination.
    pub status: SqpStatus,
    /// Variable values within their bounds.
    pub x: Vec<f64>,
    /// Row multiplier estimates, positive for lower bounds as in [`Solution::y`].
    pub y: Vec<f64>,
    /// Objective at `x`.
    pub objective: f64,
    /// Maximum absolute row violation at `x`.
    pub violation: f64,
    /// Maximum of violation, row complementarity and box-projected
    /// Lagrangian gradient norms at the returned point.
    pub kkt_residual: f64,
    /// Number of accepted steps.
    pub iterations: u64,
}

/// Invalid input or model data encountered by [`solve_nlp`].
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum SqpError {
    /// Empty, incorrectly sized or nonfinite starting vector.
    InvalidStart,
    /// Invalid KKT or step tolerance.
    InvalidTolerance,
    /// A required callback output was missing or nonfinite.
    NonFiniteEvaluation,
    /// An invalid Jacobian triplet.
    Jacobian(SparseError),
    /// The local quadratic model could not be represented.
    InvalidSubproblem,
}

impl fmt::Display for SqpError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidStart => {
                f.write_str("expected a nonempty finite start matching the variable bounds")
            }
            Self::InvalidTolerance => f.write_str("SQP tolerances must be positive and finite"),
            Self::NonFiniteEvaluation => f.write_str("nonfinite nonlinear function or derivative"),
            Self::Jacobian(error) => write!(f, "invalid Jacobian ({error})"),
            Self::InvalidSubproblem => f.write_str("cannot construct the quadratic subproblem"),
        }
    }
}

impl std::error::Error for SqpError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Jacobian(error) => Some(error),
            _ => None,
        }
    }
}

struct Model<'a> {
    nlp: &'a dyn Nlp,
    rows: &'a Bounds,
    vars: &'a Bounds,
    settings: SqpSettings,
    start: Instant,
}

struct Point {
    x: Vec<f64>,
    objective: f64,
    g: Vec<f64>,
    violation: f64,
}

struct Derivatives {
    gradient: Vec<f64>,
    jacobian: Csr<f64>,
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn norm(x: &[f64]) -> f64 {
    x.iter().fold(0., |max, v| max.max(v.abs()))
}

// A coordinate secant need not approximate curvature on coupled
// models. Require positive estimates of similar size on successive
// steps and a wide spread before switching to a diagonal metric.
fn stable(a: f64, b: f64) -> bool {
    (1e-8..=1e8).contains(&a) && (0.25..=4.).contains(&(a / b))
}

fn wide_spectrum(pairs: impl Iterator<Item = (f64, f64)>) -> bool {
    let mut lo = f64::INFINITY;
    let mut hi = 0_f64;
    let mut count = 0;
    let mut valid = 0;

    for (d, old) in pairs {
        count += 1;

        if stable(d, old) {
            valid += 1;
            lo = lo.min(d);
            hi = hi.max(d);
        }
    }
    2 * valid >= count && hi >= 1e4 * lo
}

fn project(bounds: &Bounds, i: usize, v: f64) -> f64 {
    v.clamp(bounds.lower()[i], bounds.upper()[i])
}

impl Derivatives {
    fn lagrangian_gradient(&self, y: &[f64]) -> std::borrow::Cow<'_, [f64]> {
        if y.is_empty() {
            return std::borrow::Cow::Borrowed(&self.gradient);
        }

        let grad = self.lagrangian_terms(y);
        std::borrow::Cow::Owned(grad.into_iter().map(crate::scalar::Dot::value).collect())
    }

    fn lagrangian_terms(&self, y: &[f64]) -> Vec<crate::scalar::Dot> {
        let mut grad: Vec<_> = self
            .gradient
            .iter()
            .map(|&sum| crate::scalar::Dot { sum, error: 0. })
            .collect();

        for (i, price) in y.iter().enumerate() {
            let (cols, values) = self.jacobian.row(i);

            for (&j, a) in cols.iter().zip(values) {
                grad[j as usize].accumulate(-price, *a);
            }
        }
        grad
    }
}

impl Model<'_> {
    fn stopped(&self) -> Option<SqpStatus> {
        if self
            .settings
            .control
            .as_ref()
            .is_some_and(Control::is_cancelled)
        {
            Some(SqpStatus::Interrupted)
        } else if self
            .settings
            .time_limit
            .is_some_and(|t| self.start.elapsed() >= t)
        {
            Some(SqpStatus::TimeLimit)
        } else {
            None
        }
    }

    fn evaluate(&self, x: Vec<f64>) -> Option<Point> {
        if !x.iter().all(|v| v.is_finite()) {
            return None;
        }

        let mut g = vec![f64::NAN; self.rows.len()];
        let objective = self.nlp.values(&x, &mut g);
        let mut violation = 0_f64;

        for (i, &v) in g.iter().enumerate() {
            let distance = (v - project(self.rows, i, v)).abs();
            violation = violation.max(distance);

            if !distance.is_finite() {
                return None;
            }
        }
        objective.is_finite().then_some(Point {
            x,
            objective,
            g,
            violation,
        })
    }

    fn derivatives(&self, x: &[f64]) -> Result<Derivatives, SqpError> {
        let mut gradient = vec![f64::NAN; x.len()];
        let mut entries = Vec::new();
        self.nlp.derivatives(x, &mut gradient, &mut entries);
        let jacobian =
            Csr::from_triplets(self.rows.len(), x.len(), entries).map_err(SqpError::Jacobian)?;

        if !gradient
            .iter()
            .chain(jacobian.values())
            .all(|v| v.is_finite())
        {
            return Err(SqpError::NonFiniteEvaluation);
        }

        Ok(Derivatives { gradient, jacobian })
    }

    fn kkt(&self, p: &Point, grad: &[f64], y: &[f64]) -> f64 {
        let mut residual = p.violation;

        // |x - project(x - grad)| without losing small gradients at large x.
        for (i, &v) in grad.iter().enumerate() {
            if !v.is_finite() {
                return f64::INFINITY;
            }
            let distance = if v > 0. {
                p.x[i] - self.vars.lower()[i]
            } else {
                self.vars.upper()[i] - p.x[i]
            };
            residual = residual.max(v.abs().min(distance));
        }
        for (i, &price) in y.iter().enumerate() {
            if !price.is_finite() {
                return f64::INFINITY;
            }
            let bound = if price > 0. {
                self.rows.lower()[i]
            } else {
                self.rows.upper()[i]
            };
            // A multiplier on a missing side must itself vanish.
            let error = if bound.is_finite() {
                price * (p.g[i] - bound)
            } else {
                price
            };
            residual = residual.max(error.abs());
        }
        residual
    }
}

const DENSE_LIMIT: usize = 128;

enum Hessian {
    Dense(Vec<f64>),
    Scaled(sparse::Metric),
}

impl Hessian {
    fn new(n: usize, scale: f64) -> Self {
        if n <= DENSE_LIMIT {
            let mut matrix = identity(n);
            matrix[n * n - 1] = scale.recip();
            Self::Dense(matrix)
        } else {
            let mut metric = sparse::Metric::identity();

            if scale != 1. {
                metric.set_epigraph(n, scale.recip());
            }
            Self::Scaled(metric)
        }
    }

    fn quadratic(&self, step: &[f64]) -> f64 {
        match self {
            Hessian::Dense(matrix) => matrix
                .chunks_exact(step.len())
                .zip(step)
                .map(|(row, s)| s * dot(row, step))
                .sum::<f64>(),
            Hessian::Scaled(metric) => step
                .iter()
                .enumerate()
                .map(|(i, s)| s * s * metric.at(i))
                .sum(),
        }
    }

    fn update(&mut self, step: &[f64], change: Vec<f64>, lifting: Option<&Lifting<'_>>) {
        match self {
            Self::Dense(b) => match lifting {
                Some(lift) => lift.update(b, step, &change),
                None => damped_bfgs(b, step, change),
            },
            Self::Scaled(metric) => metric.update(step, &change),
        }
    }

    fn update_accepted(
        &mut self,
        (p, d): (&Point, &Derivatives),
        (q, next): (&Point, &Derivatives),
        prices: &[f64],
        epigraph_scale: Option<f64>,
        lifting: Option<&Lifting<'_>>,
    ) {
        let mut displacement: Vec<_> = q.x.iter().zip(&p.x).map(|(a, b)| a - b).collect();
        let change = next
            .lagrangian_gradient(prices)
            .iter()
            .zip(d.lagrangian_gradient(prices).iter())
            .map(|(a, b)| a - b)
            .collect();

        // The Lagrangian is affine in the epigraph. Its change
        // carries no information about curvature in the controls.
        if epigraph_scale.is_some() {
            displacement[p.x.len() - 1] = 0.;
        }
        self.update(&displacement, change, lifting);

        if let (Some(scale), Self::Scaled(metric)) = (epigraph_scale, self) {
            metric.set_epigraph(p.x.len(), scale.recip());
        }
    }
}

fn identity(n: usize) -> Vec<f64> {
    let mut b = vec![0.; n * n];

    for i in 0..n {
        b[i * n + i] = 1.;
    }
    b
}

// A rounded BFGS update can spoil one pivot. Repair that diagonal in
// the stored model as well as the factor used by active-set refinement.
fn cholesky(b: &mut [f64], n: usize) -> Vec<f64> {
    let mut l = vec![0.; n * n];

    for i in 0..n {
        for j in 0..=i {
            let at = i * n + j;
            let previous = dot(&l[i * n..i * n + j], &l[j * n..j * n + j]);
            let mut v = b[at] - previous;

            if i == j && v <= 0. && v.is_finite() {
                let scale = previous.max(b[at].abs()).max(1.);
                let coupling = norm(&b[at + 1..(i + 1) * n]);
                let pivot = v.abs().max(coupling).max(f64::EPSILON.sqrt() * scale);
                b[at] = previous + pivot;
                v = b[at] - previous;
            }

            let entry = if i == j { v.sqrt() } else { v / l[j * n + j] };

            if !entry.is_finite() || (i == j && entry == 0.) {
                // Overflow leaves no usable curvature for this coordinate.
                for k in 0..n {
                    b[i * n + k] = 0.;
                    b[k * n + i] = 0.;
                }

                l[i * n..at].fill(0.);
                b[i * n + i] = 1.;
                l[i * n + i] = 1.;
                break;
            }

            l[at] = entry;
        }
    }

    l
}

fn damped_bfgs(b: &mut [f64], s: &[f64], mut change: Vec<f64>) {
    let n = s.len();
    let bs: Vec<_> = b.chunks_exact(n).map(|row| dot(row, s)).collect();
    let curvature = dot(s, &bs);
    let observed = dot(s, &change);

    if curvature <= 0. || !curvature.is_finite() || !observed.is_finite() {
        return;
    }

    // Powell damping ensures sᵀr ≥ 0.2 sᵀBs even with negative observed curvature.
    if observed < 0.2 * curvature {
        let theta = 0.8 * curvature / (curvature - observed);

        for (r, &v) in change.iter_mut().zip(&bs) {
            *r = theta * *r + (1. - theta) * v;
        }
    }

    let sr = dot(s, &change);

    if sr <= 0. || !sr.is_finite() {
        return;
    }

    for i in 0..n {
        for j in 0..=i {
            let v = b[i * n + j] - bs[i] * bs[j] / curvature + change[i] * change[j] / sr;
            b[i * n + j] = v;
            b[j * n + i] = v;
        }
    }
}

fn shifted(bounds: &Bounds, at: &[f64], extra: usize) -> Result<Bounds, SqpError> {
    let shift = |side: &[f64], fill| {
        side.iter()
            .zip(at)
            .map(|(a, b)| a - b)
            .chain(std::iter::repeat_n(fill, extra))
            .collect()
    };
    Bounds::new(
        shift(bounds.lower(), 0.),
        shift(bounds.upper(), f64::INFINITY),
    )
    .map_err(|_| SqpError::InvalidSubproblem)
}

enum Subproblem<'a> {
    Hard(&'a Hessian),
    Penalized(&'a Hessian, f64),
    Restoration,
}

impl Model<'_> {
    fn primary_step(
        &self,
        p: &Point,
        d: &Derivatives,
        b: &mut Hessian,
    ) -> Option<(Vec<f64>, Vec<f64>)> {
        match b {
            Hessian::Dense(dense) => {
                let l = cholesky(dense, p.x.len());
                self.active_step(p, &d.gradient, &d.jacobian, &l)
            }
            Hessian::Scaled(metric) => self.sparse_step(p, &d.gradient, &d.jacobian, metric),
        }
    }

    fn qp(
        &self,
        p: &Point,
        d: &Derivatives,
        subproblem: Subproblem<'_>,
        trust: Option<&scp::TrustRegion<'_>>,
    ) -> Result<Solution, SqpError> {
        #[cfg(feature = "trajectory-check")]
        let _timer = crate::trajectory::profile::Phase::Qp.start();

        let n = p.x.len();
        let m = p.g.len();
        let (b, elastic) = match subproblem {
            Subproblem::Hard(b) => (Some(b), None),
            Subproblem::Penalized(b, weight) => (Some(b), Some(weight)),
            Subproblem::Restoration => (None, Some(1.)),
        };
        let extra = if elastic.is_some() { 2 * m } else { 0 };
        let size = n + extra;
        let mut cost = if b.is_some() {
            d.gradient.clone()
        } else {
            vec![0.; n]
        };

        let a = if let Some(weight) = elastic {
            // Each pair of nonnegative slacks relaxes both sides of one row.
            cost.resize(size, weight);

            let mut entries = Vec::new();

            for i in 0..m {
                let (cols, values) = d.jacobian.row(i);
                entries.extend(cols.iter().zip(values).map(|(&j, &v)| (i, j as usize, v)));
                entries.extend([(i, n + 2 * i, 1.), (i, n + 2 * i + 1, -1.)]);
            }

            Csr::from_triplets(m, size, entries).map_err(|_| SqpError::InvalidSubproblem)?
        } else {
            d.jacobian.clone()
        };

        let hessian = match b {
            // Restoration minimizes linearized L1 violation plus ½‖step‖².
            // Slack prices and curvature are independent of the objective.
            None => Csr::from_triplets(size, size, (0..n).map(|i| (i, i, 1.))),
            Some(Hessian::Dense(b)) => {
                let entries = b
                    .iter()
                    .enumerate()
                    .filter(|(_, v)| **v != 0.)
                    .map(|(i, &v)| (i / n, i % n, v));
                Csr::from_triplets(size, size, entries.chain((n..size).map(|i| (i, i, 1.))))
            }
            Some(Hessian::Scaled(metric)) => Csr::from_triplets(
                size,
                size,
                (0..size).map(|i| (i, i, if i < n { metric.at(i) } else { 1. })),
            ),
        }
        .map_err(|_| SqpError::InvalidSubproblem)?;

        let problem = Problem::minimize(
            cost,
            a,
            shifted(self.rows, &p.g, 0)?,
            shifted(self.vars, &p.x, extra)?,
        )
        .and_then(|problem| problem.with_quadratic(hessian))
        .map_err(|_| SqpError::InvalidSubproblem)?;

        // Tight inner solves keep linearization errors below the outer
        // tolerance. Bound the work even when PDHG cannot certify infeasibility.
        // The line search charges the penalty times the step's linearized
        // violation, so near convergence that violation must stay below the
        // model decrease, which shrinks with the square of the KKT error.
        let mut settings = Settings {
            tolerance: (self.settings.tolerance * 1e-4).clamp(1e-12, 1e-8),
            iteration_limit: 250_000,
            check_every: 8,
            time_limit: self
                .settings
                .time_limit
                .map(|t| t.saturating_sub(self.start.elapsed())),
            control: self.settings.control.as_ref().map(Control::nested),
            ..Settings::default()
        };

        if let Some(region) = trust {
            // An absolute gap larger than the local decrease can certify
            // a zero step even with a nonzero projected gradient.
            settings.tolerance =
                (0.01 * self.settings.tolerance.min(region.radius.powi(2))).clamp(1e-13, 1e-7);

            settings.iteration_limit = 10_000;
            settings.device = region.device;
        }

        let mut solver =
            Solver::new_qp(&problem, settings).map_err(|_| SqpError::InvalidSubproblem)?;

        // The original multipliers have no role in the feasibility QP.
        if let Some(region) = trust
            && b.is_some()
        {
            solver
                .warm_start(&vec![0.; size], region.prices)
                .map_err(|_| SqpError::InvalidSubproblem)?;
        }

        Ok(solver.solve())
    }

    // A large additive constant can round every cost on the bracket to the
    // same value. Use the integral of the two gradients only when that
    // estimate fits within the rounding error of the reported cost.
    fn rounded_change(
        &self,
        p: &Point,
        d: &Derivatives,
        next: &Point,
    ) -> Result<Option<f64>, SqpStatus> {
        if next.objective != p.objective || p.objective == 0. {
            return Ok(None);
        }

        let derivative = self.derivatives(&next.x);

        if let Some(status) = self.stopped() {
            return Err(status);
        }

        Ok(derivative.ok().and_then(|derivative| {
            let delta = next
                .x
                .iter()
                .enumerate()
                .map(|(i, x)| (x - p.x[i]) * (0.5 * d.gradient[i] + 0.5 * derivative.gradient[i]))
                .sum::<f64>();
            (delta.abs() <= f64::EPSILON * p.objective.abs()).then_some(delta)
        }))
    }

    fn search(
        &self,
        p: &Point,
        d: &Derivatives,
        step: &[f64],
        weights: &[f64],
    ) -> Result<Point, SqpStatus> {
        // Convexity of distance to an interval makes the linearized change
        // an upper bound on the directional derivative of the L1 penalty.
        let merit_change = |i: usize, v: f64| {
            let distance = |v: f64| (v - project(self.rows, i, v)).abs();
            weights[i] * (distance(v) - distance(p.g[i]))
        };

        let slope = dot(&d.gradient, step)
            + p.g
                .iter()
                .enumerate()
                .map(|(i, g)| merit_change(i, g + d.jacobian.row_dot(i, step)))
                .sum::<f64>();

        if !slope.is_finite() || slope >= 0. {
            return Err(SqpStatus::LineSearchFailed);
        }

        let penalty_change = |next: &Point| {
            next.g
                .iter()
                .enumerate()
                .map(|(i, &v)| merit_change(i, v))
                .sum::<f64>()
        };

        let accepts = |next: &Point, alpha: f64| {
            next.objective - p.objective + penalty_change(next) <= 1e-4 * alpha * slope
        };

        let mut alpha = 1.;

        for _ in 0..40 {
            if let Some(status) = self.stopped() {
                return Err(status);
            }

            let x =
                p.x.iter()
                    .zip(step)
                    .enumerate()
                    .map(|(i, (v, s))| project(self.vars, i, v + alpha * s))
                    .collect();
            let trial = self.evaluate(x);

            if let Some(status) = self.stopped() {
                return Err(status);
            }

            if let Some(next) = trial {
                // In a long chain the aggregate merit can hide a single
                // badly linearized row. Shorten large steps that increase
                // the maximum violation before moving to a distant branch.
                if p.x.len() > DENSE_LIMIT
                    && alpha * norm(step) > 1. + norm(&p.x)
                    && next.violation > p.violation.max(self.settings.tolerance)
                {
                    alpha *= 0.5;
                    continue;
                }
                let mut accepted = accepts(&next, alpha);

                if !accepted && let Some(delta) = self.rounded_change(p, d, &next)? {
                    accepted = delta + penalty_change(&next) <= 1e-4 * alpha * slope;
                }

                // Even a tiny displacement can leave a large violation in
                // the original units of a steep row. Try one projection
                // before accepting such a step near convergence.
                if accepted {
                    if next.violation > self.settings.tolerance
                        && (alpha * norm(step)
                            <= self.settings.step_tolerance.sqrt() * (1. + norm(&p.x))
                            || (p.x.len() > DENSE_LIMIT
                                && next.violation <= self.settings.tolerance.sqrt()))
                        && let Some(improved) =
                            self.correct(&next, d, 0.5 * alpha * norm(step), |q| {
                                q.violation < next.violation && accepts(q, alpha)
                            })?
                    {
                        return Ok(improved);
                    }
                    return Ok(next);
                }

                if alpha >= 0.25
                    && next.violation > 0.
                    && let Some(corrected) =
                        self.correct(&next, d, 0.5 * alpha * norm(step), |q| accepts(q, alpha))?
                {
                    return Ok(corrected);
                }
            }

            alpha *= 0.5;
        }
        Err(SqpStatus::LineSearchFailed)
    }
}

/// Minimize a smooth objective with two-sided row and variable bounds by SQP.
///
/// The starting point is projected onto the variable box. Unconstrained
/// problems and box-only problems above 128 variables use limited-memory
/// BFGS with up to 32 curvature pairs. On large models, consistent
/// coordinate curvature estimates spanning at least four orders of
/// magnitude enable diagonal steps. Sparse SQP uses a spectral or diagonal
/// Hessian, band factorization or matrix-free conjugate gradients. For
/// nearly dependent equalities, a pivoted solve or orthogonal row basis
/// can avoid normal equations. On large models the solver may estimate
/// Hessian products with extra value and derivative calls inside the box.
/// Unusable probes discard the Newton trial and resume the original method.
/// Small constrained problems use dense damped BFGS. If the active set
/// cannot supply a step, [`Solver::new_qp`] solves the sparse subproblem,
/// retrying with penalized slacks if necessary.
///
/// The SQP line search measures the objective plus weighted row violations.
/// A correction can restore feasibility near curved constraints. Limited-memory
/// steps also seek the strong Wolfe curvature condition.
/// Inspect [`SqpSolution::status`] before using the result. Limits are cooperative,
/// and the initial point and its derivatives are always evaluated.
///
/// # Examples
///
/// ```
/// use jkopt::{Bounds, Nlp, SqpSettings, SqpStatus, solve_nlp};
///
/// struct Parabola;
/// impl Nlp for Parabola {
///     fn values(&self, x: &[f64], rows: &mut [f64]) -> f64 {
///         rows[0] = x[0];
///         x[0].powi(2)
///     }
///     fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Vec<(usize, usize, f64)>) {
///         grad[0] = 2. * x[0];
///         jac.push((0, 0, 1.));
///     }
/// }
/// let rows = Bounds::at_least(vec![1.])?;
/// let result = solve_nlp(&Parabola, &[0.], &rows, &Bounds::free(1), SqpSettings::default())?;
/// assert_eq!(result.status, SqpStatus::Converged);
/// assert!((result.x[0] - 1.).abs() < 1e-6);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// Returns [`SqpError`] for an empty, mismatched or nonfinite start, invalid
/// tolerances, invalid callback data at an iterate, or a model that cannot
/// be represented as a QP.
pub fn solve_nlp(
    nlp: &dyn Nlp,
    initial: &[f64],
    rows: &Bounds,
    vars: &Bounds,
    settings: SqpSettings,
) -> Result<SqpSolution, SqpError> {
    solve_nlp_with_globalization(nlp, initial, rows, vars, settings, SqpGlobalization::Merit)
}

/// Solve a smooth problem with the selected acceptance and restoration rule.
/// [`solve_nlp`] is equivalent to using [`SqpGlobalization::Merit`].
/// The step limit includes accepted feasibility steps. A failed
/// linearization is a local failure and cannot establish infeasibility
/// of the nonlinear model.
///
/// # Errors
///
/// As for [`solve_nlp`]. Nonfinite initial total violation is rejected
/// when the funnel needs that total to set its width.
///
/// ```
/// use jkopt::{Bounds, Nlp, SqpGlobalization, SqpSettings, SqpStatus, solve_nlp_with_globalization};
/// struct Square;
/// impl Nlp for Square {
///     fn values(&self, x: &[f64], g: &mut [f64]) -> f64 {
///         g[0] = x[0] * x[0];
///         x[0]
///     }
///     fn derivatives(&self, x: &[f64], grad: &mut [f64], jac: &mut Vec<(usize, usize, f64)>) {
///         grad[0] = 1.;
///         jac.push((0, 0, 2. * x[0]));
///     }
/// }
/// let r = solve_nlp_with_globalization(&Square, &[0.25], &Bounds::equal_to(vec![1.])?,
///     &Bounds::new(vec![0.], vec![2.])?, SqpSettings::default(), SqpGlobalization::Funnel)?;
/// assert_eq!(r.status, SqpStatus::Converged);
/// assert!((r.x[0] - 1.).abs() <= 1e-6);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn solve_nlp_with_globalization(
    nlp: &dyn Nlp,
    initial: &[f64],
    rows: &Bounds,
    vars: &Bounds,
    settings: SqpSettings,
    globalization: SqpGlobalization,
) -> Result<SqpSolution, SqpError> {
    let method = match globalization {
        SqpGlobalization::Funnel if !rows.is_empty() => LocalMethod::Funnel {
            trust: None,
            scenarios: 0,
        },
        _ => LocalMethod::LineSearch { scenarios: 0 },
    };
    solve_local(nlp, initial, rows, vars, settings, method, None)
}

pub(crate) enum LocalMethod<'a> {
    Funnel {
        trust: Option<crate::Device>,
        scenarios: usize,
    },
    LineSearch {
        scenarios: usize,
    },
    TrustRegion {
        device: crate::Device,
        scenarios: usize,
        trial_budget: Option<&'a mut dyn FnMut(u64) -> Duration>,
    },
}

pub(crate) fn solve_local<'a>(
    nlp: &'a dyn Nlp,
    initial: &[f64],
    rows: &'a Bounds,
    vars: &'a Bounds,
    settings: SqpSettings,
    method: LocalMethod<'_>,
    mut lifting: Option<&mut Lifting<'a>>,
) -> Result<SqpSolution, SqpError> {
    let start = Instant::now();

    if initial.is_empty() || initial.len() != vars.len() || !initial.iter().all(|v| v.is_finite()) {
        return Err(SqpError::InvalidStart);
    }

    if ![settings.tolerance, settings.step_tolerance]
        .iter()
        .all(|&v| v.is_finite() && v > 0.)
    {
        return Err(SqpError::InvalidTolerance);
    }
    let mut model = Model {
        nlp,
        rows,
        vars,
        settings,
        start,
    };

    let x = initial
        .iter()
        .enumerate()
        .map(|(i, &v)| project(vars, i, v))
        .collect();
    let p = model.evaluate(x).ok_or(SqpError::NonFiniteEvaluation)?;
    let d = model.derivatives(&p.x)?;

    let result = match method {
        LocalMethod::Funnel { trust, scenarios } => {
            funnel::solve(&mut model, p, d, trust, scenarios, lifting.as_deref_mut())?
        }
        LocalMethod::LineSearch { scenarios } => {
            sqp(&mut model, p, d, scenarios, lifting.as_deref_mut())?
        }
        LocalMethod::TrustRegion {
            device,
            scenarios,
            trial_budget,
        } => scp::solve(
            &mut model,
            p,
            d,
            device,
            scenarios,
            trial_budget,
            lifting.as_deref_mut(),
        )?,
    };

    if let Some(lift) = lifting
        && lift.changes.condensed_at.is_some()
    {
        let original = Model {
            nlp,
            rows,
            vars,
            ..model
        };
        return lift.expand(&original, result);
    }

    Ok(result)
}

fn sqp<'a>(
    model: &mut Model<'a>,
    mut p: Point,
    mut d: Derivatives,
    scenarios: usize,
    mut lifting: Option<&mut Lifting<'a>>,
) -> Result<SqpSolution, SqpError> {
    let vars = model.vars;
    let rows = model.rows;
    let bounded = vars
        .lower()
        .iter()
        .chain(vars.upper())
        .any(|v| v.is_finite());

    let limited_memory = rows.is_empty() && (vars.len() > DENSE_LIMIT || !bounded);

    let mut hessian = None;

    let mut y = vec![0.; rows.len()];
    let mut history = lbfgs::History::default();
    // Normalize the initial cost of a violation by the Jacobian row.
    // Keep penalties nondecreasing as multiplier estimates improve.
    let mut weights: Vec<f64> = (0..rows.len())
        .map(|i| {
            let scale = norm(d.jacobian.row(i).1);

            if scale == 0. {
                1.
            } else {
                1. / scale.clamp(1e-12, 1e12)
            }
        })
        .collect();

    // Scenario prices sum to -1 at an optimum. Initial scaling by
    // large gradients alone can underprice a violation of the epigraph.
    if scenarios > 1 {
        for weight in weights.iter_mut().rev().take(scenarios) {
            *weight = weight.max(1.5);
        }
    }

    let mut iterations = 0;
    let mut small = false;
    let status = 'solve: loop {
        let vars = model.vars;
        let rows = model.rows;
        let settings = &model.settings;

        if let Some(control) = &settings.control {
            control.report(Progress {
                iterations,
                ..Progress::default()
            });
        }

        if let Some(status) = model.stopped() {
            break status;
        }
        let previous = model.kkt(&p, &d.lagrangian_gradient(&y), &y);

        if previous <= settings.tolerance {
            break SqpStatus::Converged;
        }

        if small {
            break SqpStatus::StepTooSmall;
        }

        if iterations >= settings.iteration_limit {
            break SqpStatus::IterationLimit;
        }

        // An unrelated large (possibly fixed) coordinate must not
        // suppress progress on the other axes.
        let small_step = |s: &[f64]| {
            s.iter()
                .zip(&p.x)
                .all(|(v, x)| v.abs() <= settings.step_tolerance * (1. + x.abs()))
        };

        if limited_memory {
            // Try curvature products only after the cheaper two-loop
            // method has had time to build its history.
            let (next, next_d) = if iterations >= 16
                && vars.len() > DENSE_LIMIT
                && !history.wide()
                && let Some((step, _)) = model.newton_step(&p, &d)
                && let Some(trial) = model.wolfe(&p, &d, &step)?
            {
                trial
            } else {
                if let Some(status) = model.stopped() {
                    break status;
                }

                let step = if bounded {
                    history.projected_direction(&p, &d, vars)
                } else {
                    history.direction(&d.gradient, false)
                };

                // Wolfe search can expand a short trial. Test the actual
                // displacement after the search if the gradient is still large.
                let length = norm(&step);

                if length == 0. || (small_step(&step) && small_step(&d.gradient)) {
                    break SqpStatus::StepTooSmall;
                }
                let Some(trial) = model.wolfe(&p, &d, &step)? else {
                    break model.stopped().unwrap_or(SqpStatus::LineSearchFailed);
                };
                trial
            };

            let s: Vec<_> = next.x.iter().zip(&p.x).map(|(a, b)| a - b).collect();
            small = small_step(&s);
            let change = next_d
                .gradient
                .iter()
                .zip(&d.gradient)
                .map(|(a, b)| a - b)
                .collect();
            history.update_box(&p, &next, bounded.then_some(vars), s, change);
            p = next;
            d = next_d;
            iterations += 1;
            continue;
        }

        let n = vars.len();
        let b = hessian.get_or_insert_with(|| Hessian::new(n, 1.));
        let update_weights = |weights: &mut [f64], prices: &[f64]| {
            for (weight, price) in weights.iter_mut().zip(prices) {
                *weight = weight.max(1.5 * price.abs());
            }
        };

        let previous_price = lifting.as_ref().map_or(0., |_| norm(&y));
        let (mut next, grad) = 'step: {
            // Only commit penalty changes for a successful Newton trial.
            // On rejection retry with the ordinary SQP approximation.
            // The sparse projection often converges on its own in a
            // few cheap iterations. Reserve the costlier tangent solve
            // for persistent residuals on these larger systems.
            let delay = if newton::local_rows(&d.jacobian) {
                16
            } else {
                5
            };

            if iterations >= delay
                && n > DENSE_LIMIT
                && let Some((step, prices)) = model.newton_step(&p, &d)
            {
                let grad = d.lagrangian_gradient(&prices);

                if model.kkt(&p, &grad, &prices) <= settings.tolerance {
                    y = prices;
                    break 'solve SqpStatus::Converged;
                }

                let mut candidate = weights.clone();
                update_weights(&mut candidate, &prices);

                if !small_step(&step)
                    && let Ok(next) = model.search(&p, &d, &step, &candidate)
                {
                    weights = candidate;
                    y = prices;
                    break 'step (next, grad);
                }
            }
            if let Some(status) = model.stopped() {
                break 'solve status;
            }

            let trial = model.primary_step(&p, &d, b);

            let step = if let Some((step, prices)) = trial {
                y = prices;
                step
            } else {
                if let Some(status) = model.stopped() {
                    break 'solve status;
                }
                let mut qp = model.qp(&p, &d, Subproblem::Hard(b), None)?;

                if qp.status != Status::Optimal && !rows.is_empty() && model.stopped().is_none() {
                    qp = model.qp(
                        &p,
                        &d,
                        Subproblem::Penalized(b, norm(&weights).max(10.)),
                        None,
                    )?;
                }
                if let Some(status) = model.stopped() {
                    break 'solve status;
                }

                if qp.status != Status::Optimal {
                    break 'solve SqpStatus::SubproblemFailed(qp.status);
                }

                y = qp.y;
                qp.x.truncate(n);
                qp.x
            };

            if let Some(status) = model.stopped() {
                break 'solve status;
            }

            // A zero direction can carry the first accurate multiplier estimate.
            let grad = d.lagrangian_gradient(&y);

            if model.kkt(&p, &grad, &y) <= settings.tolerance {
                break 'solve SqpStatus::Converged;
            }

            if small_step(&step) {
                break 'solve SqpStatus::StepTooSmall;
            }

            update_weights(&mut weights, &y);
            let next = match model.search(&p, &d, &step, &weights) {
                Ok(next) => next,
                Err(status) => break 'solve status,
            };

            (next, grad)
        };
        let mut next_d = model.derivatives(&next.x)?;

        let reset = lifting.as_deref().and_then(|lift| {
            let merit = |q: &Point| {
                q.g.iter()
                    .enumerate()
                    .map(|(i, &v)| weights[i] * (v - project(rows, i, v)).abs())
                    .sum::<f64>()
            };

            lift.reset(model, (previous, previous_price), &y, &next, &next_d, |q| {
                q.objective - next.objective + (merit(q) - merit(&next)) <= 0.
            })
        });

        if let Some(status) = model.stopped() {
            break status;
        }

        if let (Some(rolled), Some(lift)) = (reset, lifting.as_deref_mut()) {
            lift.changes.resets += 1;
            (next, next_d) = rolled;
        }

        let s: Vec<_> = next.x.iter().zip(&p.x).map(|(a, b)| a - b).collect();
        small = small_step(&s);
        // Both gradients use the same multipliers to isolate curvature in x.
        let change = next_d
            .lagrangian_gradient(&y)
            .iter()
            .zip(grad.iter())
            .map(|(a, b)| a - b)
            .collect();
        b.update(&s, change, lifting.as_deref());

        p = next;
        d = next_d;
        iterations += 1;

        if let Some(lift) = lifting.as_deref_mut()
            && lift.condense(
                model,
                (&mut p, &mut d, &mut y),
                b,
                previous,
                iterations,
                |_, _| true,
            )
        {
            weights = lift.keep(&weights);
            small = false;
            lifting = None;
        }
    };

    Ok(SqpSolution {
        status,
        kkt_residual: model.kkt(&p, &d.lagrangian_gradient(&y), &y),
        x: p.x,
        y,
        objective: p.objective,
        violation: p.violation,
        iterations,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn indefinite_and_overflowing_blocks_leave_good_curvature_intact() {
        let n = 6;
        let mut b = identity(n);
        b[0] = 4.;
        b[1] = 1.;
        b[n] = 1.;
        b[n + 1] = 2.;
        b[2 * n + 2] = 0.;
        b[2 * n + 3] = 2.;
        b[3 * n + 2] = 2.;
        b[3 * n + 3] = -1.;
        b[4 * n + 4] = f64::NAN;
        b[5 * n + 4] = f64::MAX;
        b[4 * n + 5] = f64::MAX;
        let l = cholesky(&mut b, n);
        assert_eq!([b[0], b[1], b[n], b[n + 1]], [4., 1., 1., 2.]);
        assert_eq!([b[2 * n + 3], b[3 * n + 2]], [2., 2.]);
        assert_eq!(b[4 * n + 5], 0.);

        for i in 0..n {
            assert!(l[i * n + i] > 0.);

            for j in 0..n {
                let q = dot(&l[i * n..(i + 1) * n], &l[j * n..(j + 1) * n]);
                assert!((b[i * n + j] - q).abs() <= 1e-14);
            }
        }

        let repaired = b.clone();
        assert_eq!(cholesky(&mut b, n), l);
        assert_eq!(b, repaired);
    }

    #[test]
    fn negative_curvature_is_damped() {
        let mut b = identity(2);
        damped_bfgs(&mut b, &[1., 0.], vec![-3., 2.]);
        assert!((b[0] - 0.2).abs() < 1e-14);
        assert_eq!(b[1], b[2]);
        assert!(b[0] * b[3] > b[1] * b[2]);
    }
}
