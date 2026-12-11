//! The iteration engine interface and its CPU implementation.
//!
//! An [`Engine`] owns the scaled problem and the iterates in its working
//! precision, wherever they live. The controller never sees a vector during
//! iteration: it asks for a batch of steps and receives a few scalars, which
//! is the only shape that stays cheap when the iterates are on a GPU and
//! every host round trip is a synchronization point.

use crate::scalar::Real;
use crate::sparse::Csr;

/// The scaled problem an engine iterates on, in `f64`.
pub(crate) struct ScaledProblem {
    pub(crate) matrix: Csr<f64>,
    pub(crate) objective: Vec<f64>,
    pub(crate) row_lower: Vec<f64>,
    pub(crate) row_upper: Vec<f64>,
    pub(crate) var_lower: Vec<f64>,
    pub(crate) var_upper: Vec<f64>,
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

/// Distance between the restart anchor and the point restarted to.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Drift {
    pub(crate) primal: f64,
    pub(crate) dual: f64,
}

/// Restarted reflected Halpern PDHG on one device.
///
/// The engine keeps a current iterate `z`, an anchor `z₀`, and the candidate
/// `T(z)` produced by the most recent call to [`advance`](Engine::advance).
pub(crate) trait Engine {
    /// Makes the scaled point `(x, y)` both the iterate and the anchor.
    fn set_iterate(&mut self, x: &[f64], y: &[f64]);

    /// Runs `iterations >= 1` steps and reports the movement of the last one,
    /// whose PDHG output becomes the candidate.
    fn advance(&mut self, steps: Steps, iterations: u32) -> Movement;

    /// Restarts to the candidate: it becomes the iterate and the anchor.
    fn restart(&mut self) -> Drift;

    /// Copies the scaled candidate out.
    fn read_candidate(&self, x: &mut [f64], y: &mut [f64]);

    /// Replaces the scaled objective, keeping the iterates.
    fn set_objective(&mut self, objective: &[f64]);

    /// Replaces the scaled row bounds, keeping the iterates.
    fn set_row_bounds(&mut self, lower: &[f64], upper: &[f64]);

    /// Replaces the scaled variable bounds, keeping the iterates.
    fn set_var_bounds(&mut self, lower: &[f64], upper: &[f64]);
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
    x: Vec<T>,
    y: Vec<T>,
    anchor_x: Vec<T>,
    anchor_y: Vec<T>,
    candidate_x: Vec<T>,
    candidate_y: Vec<T>,
    /// The reflected primal point `2x̂ − x` that the dual step reads.
    reflected: Vec<T>,
    delta_x: Vec<T>,
    /// Steps taken since the anchor was last set.
    inner: u32,
}

fn cast<T: Real>(values: &[f64]) -> Vec<T> {
    values.iter().map(|&v| T::from_f64(v)).collect()
}

impl<T: Real> CpuEngine<T> {
    pub(crate) fn new(problem: &ScaledProblem) -> Self {
        let (rows, cols) = (problem.matrix.nrows(), problem.matrix.ncols());
        let matrix: Csr<T> = problem.matrix.cast();
        Self {
            transpose: matrix.transpose(),
            matrix,
            objective: cast(&problem.objective),
            row_lower: cast(&problem.row_lower),
            row_upper: cast(&problem.row_upper),
            var_lower: cast(&problem.var_lower),
            var_upper: cast(&problem.var_upper),
            x: vec![T::ZERO; cols],
            y: vec![T::ZERO; rows],
            anchor_x: vec![T::ZERO; cols],
            anchor_y: vec![T::ZERO; rows],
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
        // Halpern weight k / (k + 1) for the k-th step since the anchor.
        let k = f64::from(self.inner) + 1.0;
        let weight = T::from_f64(k / (k + 1.0));
        let anchor_weight = T::ONE - weight;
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
            self.x[col] = weight * reflected + anchor_weight * self.anchor_x[col];
            if record {
                let delta = proximal - x;
                self.candidate_x[col] = proximal;
                self.delta_x[col] = delta;
                movement.primal_sq += delta.to_f64() * delta.to_f64();
            }
        }

        for row in 0..self.y.len() {
            let y = self.y[row];
            let shifted = y * inv_sigma - self.matrix.row_dot(row, &self.reflected);
            // The dual proximal step: only the part of `shifted` outside
            // [-upper, -lower] survives, so a row with no bound on one side
            // can never get a multiplier of the matching sign.
            let inside = shifted.max(-self.row_upper[row]).min(-self.row_lower[row]);
            let proximal = sigma * (shifted - inside);
            let reflected = two * proximal - y;
            self.y[row] = weight * reflected + anchor_weight * self.anchor_y[row];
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

fn distance<T: Real>(a: &[T], b: &[T]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(&a, &b)| {
            let delta = (a - b).to_f64();
            delta * delta
        })
        .sum::<f64>()
        .sqrt()
}

impl<T: Real> Engine for CpuEngine<T> {
    fn set_iterate(&mut self, x: &[f64], y: &[f64]) {
        self.x = cast(x);
        self.y = cast(y);
        self.anchor_x.clone_from(&self.x);
        self.anchor_y.clone_from(&self.y);
        self.inner = 0;
    }

    fn advance(&mut self, steps: Steps, iterations: u32) -> Movement {
        for _ in 1..iterations {
            self.step(steps, false);
        }
        self.step(steps, true)
    }

    fn restart(&mut self) -> Drift {
        let drift = Drift {
            primal: distance(&self.candidate_x, &self.anchor_x),
            dual: distance(&self.candidate_y, &self.anchor_y),
        };
        self.x.clone_from(&self.candidate_x);
        self.y.clone_from(&self.candidate_y);
        self.anchor_x.clone_from(&self.candidate_x);
        self.anchor_y.clone_from(&self.candidate_y);
        self.inner = 0;
        drift
    }

    fn read_candidate(&self, x: &mut [f64], y: &mut [f64]) {
        for (out, value) in x.iter_mut().zip(&self.candidate_x) {
            *out = value.to_f64();
        }
        for (out, value) in y.iter_mut().zip(&self.candidate_y) {
            *out = value.to_f64();
        }
    }

    fn set_objective(&mut self, objective: &[f64]) {
        self.objective = cast(objective);
    }

    fn set_row_bounds(&mut self, lower: &[f64], upper: &[f64]) {
        self.row_lower = cast(lower);
        self.row_upper = cast(upper);
    }

    fn set_var_bounds(&mut self, lower: &[f64], upper: &[f64]) {
        self.var_lower = cast(lower);
        self.var_upper = cast(upper);
    }
}
