//! The iteration engine interface and its CPU implementation.
//!
//! An [`Engine`] owns the scaled matrix and the iterates in its working
//! precision, wherever they live. The controller never sees a vector during
//! iteration: it asks for a batch of steps and receives a few scalars, which
//! is the only shape that stays cheap when the iterates are on a GPU and
//! every host round trip is a synchronization point.
//!
//! The engine does not iterate on the point itself but on a correction to a
//! *center* that the controller keeps in `f64`. Each time the controller
//! recenters, it hands over the problem vectors shifted by the center, and
//! the correction starts again from zero. Rounding in the working precision
//! is then relative to the size of the correction, which shrinks as the solve
//! converges, instead of the size of the point. This is what lets an `f32`
//! engine reach residuals far below `f32` resolution of the solution.

use crate::scalar::Real;
use crate::sparse::Csr;

/// The scaled problem vectors relative to a center `(x̄, ȳ)`, in `f64`.
pub(crate) struct Centered<'a> {
    /// `c − Aᵀȳ`.
    pub(crate) objective: &'a [f64],
    /// Row bounds minus `A x̄`.
    pub(crate) row_lower: &'a [f64],
    pub(crate) row_upper: &'a [f64],
    /// Variable bounds minus `x̄`.
    pub(crate) var_lower: &'a [f64],
    pub(crate) var_upper: &'a [f64],
    /// `ȳ`. The engine may round it: it only decides which rows are
    /// inactive, and the rounding error of one recentering is removed by
    /// the next.
    pub(crate) dual_center: &'a [f64],
}

/// Primal and dual step sizes `τ` and `σ`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Steps {
    pub(crate) primal: f64,
    pub(crate) dual: f64,
}

/// How far one PDHG application moved the current iterate `z = (x, y)`.
///
/// With `Δ = T(z) − z`, the controller combines these into the fixed-point
/// error that drives restarts.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Movement {
    /// `‖Δx‖²`.
    pub(crate) primal_sq: f64,
    /// `‖Δy‖²`.
    pub(crate) dual_sq: f64,
    /// `Δyᵀ A Δx`.
    pub(crate) cross: f64,
}

/// The device an engine runs on stopped answering, or rejected a kernel.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct DeviceFailure;

/// Restarted reflected Halpern PDHG on one device.
///
/// The engine keeps a current correction `z`, anchored at the origin, and
/// the candidate `T(z)` produced by the most recent call to
/// [`advance`](Engine::advance).
pub(crate) trait Engine {
    /// Replaces the problem vectors and restarts the correction at zero.
    fn recenter(&mut self, problem: &Centered<'_>);

    /// Runs `iterations >= 1` steps and reports the movement of the last one,
    /// whose PDHG output becomes the candidate.
    fn advance(&mut self, steps: Steps, iterations: u32) -> Result<Movement, DeviceFailure>;

    /// Copies the candidate correction out, in scaled coordinates.
    fn read_candidate(&self, x: &mut [f64], y: &mut [f64]) -> Result<(), DeviceFailure>;
}

/// The reference engine: single-threaded, safe Rust, no dependencies.
///
/// Each step is two fused passes. The first walks the columns, computing
/// `Aᵀy` row by row on the transpose and updating `x` in the same loop; the
/// second walks the rows the same way for `y`. Reductions accumulate in
/// `f64` regardless of `T`.
pub(crate) struct CpuEngine<T> {
    matrix: Csr<T>,
    transpose: Csr<T>,
    objective: Vec<T>,
    row_lower: Vec<T>,
    row_upper: Vec<T>,
    var_lower: Vec<T>,
    var_upper: Vec<T>,
    dual_center: Vec<T>,
    x: Vec<T>,
    y: Vec<T>,
    candidate_x: Vec<T>,
    candidate_y: Vec<T>,
    /// The reflected primal point `2x̂ − x` that the dual step reads.
    reflected: Vec<T>,
    delta_x: Vec<T>,
    /// Steps taken since the last recentering.
    inner: u32,
}

fn cast<T: Real>(values: &[f64]) -> Vec<T> {
    values.iter().map(|&v| T::from_f64(v)).collect()
}

impl<T: Real> CpuEngine<T> {
    /// Loads the scaled matrix. The engine is unusable until the first
    /// [`recenter`](Engine::recenter) supplies the problem vectors.
    pub(crate) fn new(scaled_matrix: &Csr<f64>) -> Self {
        let (rows, cols) = (scaled_matrix.nrows(), scaled_matrix.ncols());
        let matrix: Csr<T> = scaled_matrix.cast();
        Self {
            transpose: matrix.transpose(),
            matrix,
            objective: vec![T::ZERO; cols],
            row_lower: vec![T::ZERO; rows],
            row_upper: vec![T::ZERO; rows],
            var_lower: vec![T::ZERO; cols],
            var_upper: vec![T::ZERO; cols],
            dual_center: vec![T::ZERO; rows],
            x: vec![T::ZERO; cols],
            y: vec![T::ZERO; rows],
            candidate_x: vec![T::ZERO; cols],
            candidate_y: vec![T::ZERO; rows],
            reflected: vec![T::ZERO; cols],
            delta_x: vec![T::ZERO; cols],
            inner: 0,
        }
    }

    /// One step. When `record` is set, the PDHG output is stored as the
    /// candidate and its movement is measured.
    fn step(&mut self, steps: Steps, record: bool) -> Movement {
        let tau = T::from_f64(steps.primal);
        let sigma = T::from_f64(steps.dual);
        let inv_sigma = T::from_f64(1.0 / steps.dual);
        // Halpern weight k / (k + 1) for the k-th step; the anchor is the
        // origin, so its term vanishes.
        let k = f64::from(self.inner) + 1.0;
        let weight = T::from_f64(k / (k + 1.0));
        let two = T::ONE + T::ONE;
        let mut movement = Movement {
            primal_sq: 0.0,
            dual_sq: 0.0,
            cross: 0.0,
        };

        for col in 0..self.x.len() {
            let x = self.x[col];
            let gradient = self.objective[col] - self.transpose.row_dot(col, &self.y);
            let proximal = (x - tau * gradient)
                .max(self.var_lower[col])
                .min(self.var_upper[col]);
            let reflected = two * proximal - x;
            self.reflected[col] = reflected;
            self.x[col] = weight * reflected;
            if record {
                let delta = proximal - x;
                self.candidate_x[col] = proximal;
                self.delta_x[col] = delta;
                movement.primal_sq += delta.to_f64() * delta.to_f64();
            }
        }

        for row in 0..self.y.len() {
            let y = self.y[row];
            let center = self.dual_center[row];
            let activity = self.matrix.row_dot(row, &self.reflected);
            // The dual proximal step, written for the full multiplier
            // `center + y`. A row whose target lies within its bounds gets a
            // full multiplier of exactly zero, so a row with no bound on one
            // side can never get a multiplier of the matching sign. Otherwise
            // the multiplier moves by the violation of the bound it hit;
            // forming `activity − bound` directly keeps that violation
            // accurate when `y/σ` dwarfs it.
            let target = activity - (center + y) * inv_sigma;
            let projected = target.max(self.row_lower[row]).min(self.row_upper[row]);
            let proximal = if projected == target {
                -center
            } else {
                y - sigma * (activity - projected)
            };
            let reflected = two * proximal - y;
            self.y[row] = weight * reflected;
            if record {
                let delta = (proximal - y).to_f64();
                self.candidate_y[row] = proximal;
                movement.dual_sq += delta * delta;
                movement.cross += delta * self.matrix.row_dot(row, &self.delta_x).to_f64();
            }
        }

        self.inner += 1;
        movement
    }
}

impl<T: Real> Engine for CpuEngine<T> {
    fn recenter(&mut self, problem: &Centered<'_>) {
        self.objective = cast(problem.objective);
        self.row_lower = cast(problem.row_lower);
        self.row_upper = cast(problem.row_upper);
        self.var_lower = cast(problem.var_lower);
        self.var_upper = cast(problem.var_upper);
        self.dual_center = cast(problem.dual_center);
        self.x.fill(T::ZERO);
        self.y.fill(T::ZERO);
        self.inner = 0;
    }

    fn advance(&mut self, steps: Steps, iterations: u32) -> Result<Movement, DeviceFailure> {
        for _ in 1..iterations {
            self.step(steps, false);
        }
        Ok(self.step(steps, true))
    }

    fn read_candidate(&self, x: &mut [f64], y: &mut [f64]) -> Result<(), DeviceFailure> {
        for (out, value) in x.iter_mut().zip(&self.candidate_x) {
            *out = value.to_f64();
        }
        for (out, value) in y.iter_mut().zip(&self.candidate_y) {
            *out = value.to_f64();
        }
        Ok(())
    }
}
