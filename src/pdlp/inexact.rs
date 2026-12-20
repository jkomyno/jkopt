//! Experimental: PDHG with an inexact proximal primal step (PDHCG-II).
//!
//! PDHCG-II (Li, Huang, Liu, Ge and Ye, arXiv:2602.23967) keeps the exact
//! primal subproblem `argmin_{x∈X} ½xᵀQx + gᵀx + ‖x − x_k‖²/(2τ)` and
//! solves it approximately, here by projected gradient with Barzilai–Borwein
//! steps warm started at `x_k`, to the adaptive tolerance of eq. 10:
//! `ε_k = min(ε_{k−1}, max(γ ω ‖x_k − x_{k−1}‖ / τ, ε_min))`.
//!
//! Selected only by the `JKOPT_QP_PRIMAL=pdhcg` environment variable, to
//! compare with the split step on the same inputs.

use super::engine::{
    Centered, DeviceFailure, DualPass, Engine, Movement, Pending, Steps, cast, halpern_weight,
};
use crate::{Csr, Real};

/// `γ` of eq. 10.
const TOLERANCE_FACTOR: f64 = 5e-4;
/// `ε_min` of eq. 10.
const TOLERANCE_FLOOR: f64 = 1e-9;
/// Inner iterations per outer step; the paper does not state a cap.
const INNER_LIMIT: u32 = 100;

pub(super) struct InexactEngine<T> {
    matrix: Csr<T>,
    transpose: Csr<T>,
    quadratic: Csr<T>,
    /// The row sum bound on `‖Q‖`, for the first inner step.
    curvature_bound: f64,
    objective: Vec<T>,
    row_lower: Vec<T>,
    row_upper: Vec<T>,
    var_lower: Vec<T>,
    var_upper: Vec<T>,
    dual_center: Vec<T>,
    x: Vec<T>,
    /// `Q x`.
    qx: Vec<T>,
    y: Vec<T>,
    candidate_x: Vec<T>,
    candidate_y: Vec<T>,
    reflected: Vec<T>,
    delta_x: Vec<T>,
    /// The linear term `g = c − Aᵀy` of the subproblem and inner scratch.
    linear: Vec<T>,
    gradient: Vec<T>,
    trial: Vec<T>,
    q_trial: Vec<T>,
    trial_gradient: Vec<T>,
    /// `ε_k`.
    tolerance: f64,
    inner: u32,
    /// Inner iterations over the session, for the experiment's report.
    inner_total: u64,
}

impl<T: Real> InexactEngine<T> {
    pub(super) fn new(matrix: &Csr<f64>, quadratic: &Csr<f64>) -> Self {
        let curvature_bound = (0..quadratic.nrows())
            .map(|row| quadratic.row(row).1.iter().map(|v| v.abs()).sum::<f64>())
            .fold(0.0, f64::max);
        let matrix: Csr<T> = matrix.cast();
        let (rows, cols) = (matrix.nrows(), matrix.ncols());
        let zeros = |len| vec![T::ZERO; len];
        Self {
            transpose: matrix.transpose(),
            matrix,
            quadratic: quadratic.cast(),
            curvature_bound,
            objective: zeros(cols),
            row_lower: zeros(rows),
            row_upper: zeros(rows),
            var_lower: zeros(cols),
            var_upper: zeros(cols),
            dual_center: zeros(rows),
            x: zeros(cols),
            qx: zeros(cols),
            y: zeros(rows),
            candidate_x: zeros(cols),
            candidate_y: zeros(rows),
            reflected: zeros(cols),
            delta_x: zeros(cols),
            linear: zeros(cols),
            gradient: zeros(cols),
            trial: zeros(cols),
            q_trial: zeros(cols),
            trial_gradient: zeros(cols),
            tolerance: f64::INFINITY,
            inner: 0,
            inner_total: 0,
        }
    }

    fn project(&self, col: usize, value: T) -> T {
        value.max(self.var_lower[col]).min(self.var_upper[col])
    }

    /// Solves the primal subproblem into `candidate_x`, with `Q` times it in
    /// `q_trial`, by projected Barzilai–Borwein gradient steps from `x`.
    fn primal(&mut self, tau: f64) {
        let inverse_tau = T::from_f64(1.0 / tau);

        for col in 0..self.x.len() {
            self.linear[col] = self.objective[col] - self.transpose.row_dot(col, &self.y);
        }

        // Start at x_k, where Q x_k is known and the proximal term vanishes.
        self.candidate_x.copy_from_slice(&self.x);
        self.q_trial.copy_from_slice(&self.qx);

        for col in 0..self.x.len() {
            self.gradient[col] = self.q_trial[col] + self.linear[col];
        }
        let mut length = 1.0 / (1.0 / tau + self.curvature_bound);

        for pass in 0..INNER_LIMIT {
            // The projected gradient mapping with step τ measures
            // stationarity. Take one step at least: x_k itself solves the
            // subproblem only at a fixed point.
            let mut stationarity = 0.0;

            for col in 0..self.x.len() {
                let z = self.candidate_x[col];
                let moved = z - self.project(col, z - T::from_f64(tau) * self.gradient[col]);
                stationarity += (moved * inverse_tau).to_f64().powi(2);
            }

            if pass > 0 && stationarity.sqrt() <= self.tolerance {
                break;
            }

            let step = T::from_f64(length);

            for col in 0..self.x.len() {
                let z = self.candidate_x[col];
                self.trial[col] = self.project(col, z - step * self.gradient[col]);
            }
            self.quadratic.mul_vec(&self.trial, &mut self.q_trial);
            self.inner_total += 1;
            let (mut ss, mut sy) = (0.0, 0.0);

            for col in 0..self.x.len() {
                let gradient = self.q_trial[col]
                    + self.linear[col]
                    + (self.trial[col] - self.x[col]) * inverse_tau;
                let s = (self.trial[col] - self.candidate_x[col]).to_f64();
                ss += s * s;
                sy += s * (gradient - self.gradient[col]).to_f64();
                self.trial_gradient[col] = gradient;
            }
            core::mem::swap(&mut self.candidate_x, &mut self.trial);
            core::mem::swap(&mut self.gradient, &mut self.trial_gradient);

            if ss == 0.0 {
                break;
            }
            // BB1, kept within the strong convexity and the curvature bound.
            length = if sy > 0.0 { ss / sy } else { tau }
                .clamp(1.0 / (1.0 / tau + self.curvature_bound), tau);
        }
    }

    fn step(&mut self, steps: Steps, record: bool) -> Movement {
        let weight: T = halpern_weight(self.inner + 1);
        let two = T::ONE + T::ONE;
        self.primal(steps.primal);
        let mut primal_sq = 0.0;

        for col in 0..self.x.len() {
            let old = self.x[col];
            let delta = self.candidate_x[col] - old;
            self.delta_x[col] = delta;
            self.reflected[col] = self.candidate_x[col] + delta;
            self.x[col] = weight * (old + two * delta);
            self.qx[col] = weight * (two * self.q_trial[col] - self.qx[col]);
            primal_sq += delta.to_f64().powi(2);
        }

        // Eq. 10, with ω = √(σ/τ).
        let omega = (steps.dual / steps.primal).sqrt();
        let target = TOLERANCE_FACTOR * omega * primal_sq.sqrt() / steps.primal;
        self.tolerance = self.tolerance.min(target.max(TOLERANCE_FLOOR));

        let dual = DualPass {
            matrix: &self.matrix,
            reflected: &self.reflected,
            delta_x: &self.delta_x,
            lower: &self.row_lower,
            upper: &self.row_upper,
            center: &self.dual_center,
            sigma: T::from_f64(steps.dual),
            inv_sigma: T::from_f64(1.0 / steps.dual),
            weight,
            record,
        };
        let (dual_sq, cross) = dual.run(0, &mut self.y, &mut self.candidate_y);
        self.inner += 1;

        Movement {
            primal_sq: if record { primal_sq } else { 0.0 },
            dual_sq,
            cross,
            auxiliary_sq: 0.0,
            auxiliary_cross: 0.0,
        }
    }
}

impl<T> Drop for InexactEngine<T> {
    fn drop(&mut self) {
        if std::env::var_os("JKOPT_QP_REPORT").is_some() {
            eprintln!("inexact: {} inner products", self.inner_total);
        }
    }
}

impl<T: Real> Engine for InexactEngine<T> {
    fn recenter(&mut self, problem: &Centered<'_>) {
        self.objective = cast(problem.objective);
        self.row_lower = cast(problem.row_lower);
        self.row_upper = cast(problem.row_upper);
        self.var_lower = cast(problem.var_lower);
        self.var_upper = cast(problem.var_upper);
        self.dual_center = cast(problem.dual_center);
        self.x.fill(T::ZERO);
        self.qx.fill(T::ZERO);
        self.y.fill(T::ZERO);
        self.inner = 0;
    }

    fn advance(
        &mut self,
        steps: Steps,
        iterations: u32,
    ) -> Pending<'_, Result<Movement, DeviceFailure>> {
        for _ in 1..iterations {
            self.step(steps, false);
        }
        Box::pin(core::future::ready(Ok(self.step(steps, true))))
    }

    fn read_candidate(&self, x: &mut [f64], y: &mut [f64]) {
        for (out, value) in x.iter_mut().zip(&self.candidate_x) {
            *out = value.to_f64();
        }

        for (out, value) in y.iter_mut().zip(&self.candidate_y) {
            *out = value.to_f64();
        }
    }
}
