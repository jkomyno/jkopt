//! Auxiliary-variable splitting of a convex quadratic objective.
//!
//! The identity `½ xᵀQx = max_w xᵀQw − ½ wᵀQw` for `Q ⪰ 0` turns the
//! quadratic program into a saddle problem in which `Q` only couples `x`
//! with a free auxiliary variable `w`. PDHG with `x` primal and `(w, y)`
//! dual then needs no inner solve and no linearization:
//!
//! ```text
//! x⁺ = Π_X(x − τ (c + Q w − Aᵀ y))
//! w⁺ = (w + β (2x⁺ − x)) / (1 + β)
//! y⁺ = the usual dual step at 2x⁺ − x
//! ```
//!
//! This is the method of cuPDQPx (Lu, Peng and Yang, arXiv:2610.38706,
//! eq. 10). The step is a proximal-point step in the metric
//!
//! ```text
//!     [ I/τ   −Q    Aᵀ  ]
//! P = [ −Q    Q/β   0   ]
//!     [ A     0     I/σ ]
//! ```
//!
//! which is positive semidefinite when `‖τβQ + τσAᵀA‖₂ ≤ 1`. With
//! `τ = η/ω`, `σ = ηω/δ` and `β = ηδω` that reads
//! `η² ‖δQ + δ⁻¹AᵀA‖₂ ≤ 1` for any primal weight `ω`, so the step
//! is firmly nonexpansive there and takes reflection and Halpern anchoring
//! like the LP step does.

use super::engine::{
    CenterVectors, Centered, DeviceFailure, DualPass, DualSnapshot, Engine, Movement, Pending,
    Steps, copy_to_f64, halpern_weight,
};
use super::scaling::norm;
use crate::{Csr, Real};

/// The fraction of the largest step the metric allows.
const STEP_FACTOR: f64 = 0.99;
/// Damping `γ_δ` of the quadratic weight update (eq. 31).
const DELTA_DAMPING: f64 = 0.1;
/// Largest factor `κ_δ` by which one restart may change the quadratic weight.
const DELTA_LIMIT: f64 = 1.2;
/// Movements below this fraction of the primal one say nothing about
/// balance; the quadratic weight then stays where it is.
const NEGLIGIBLE: f64 = 1e-8;
/// Golden-section evaluations of `‖δQ + δ⁻¹AᵀA‖₂` for the first weight.
const SECTIONS: usize = 12;
/// Power iterations per norm estimate during the search and after an update.
const SEARCH_PASSES: usize = 100;
/// Power iterations for the norm that sets the first step.
const FINAL_PASSES: usize = 1000;
/// Relative eigen-residual at which a power iteration stops.
const POWER_TOLERANCE: f64 = 1e-4;

/// PDHG on `(x, w, y)` for a QP without cones, in the working precision.
///
/// The auxiliary variable is kept as a correction to its own center
/// `w̄ = x̄ + o`, where `x̄` is the primal center the controller hands over
/// and the offset `o` is carried by the engine across recenterings. A
/// recentering then anchors Halpern at the full candidate `(x, w, y)`.
/// `Q w` is kept with `w` and updated from the product `Q (2x⁺ − x)` that
/// the step needs anyway, so a step costs one product with each of `A`,
/// `Aᵀ` and `Q`.
pub(super) struct SplitEngine<T> {
    matrix: Csr<T>,
    transpose: Csr<T>,
    quadratic: Csr<T>,
    center: CenterVectors<Vec<T>>,
    x: Vec<T>,
    y: Vec<T>,
    w: Vec<T>,
    /// `Q w`.
    qw: Vec<T>,
    /// `o = w̄ − x̄` and `Q o`.
    offset: Vec<T>,
    q_offset: Vec<T>,
    candidate_x: Vec<T>,
    candidate_y: Vec<T>,
    candidate_w: Vec<T>,
    candidate_qw: Vec<T>,
    /// `2x⁺ − x` and `Q (2x⁺ − x)`.
    reflected: Vec<T>,
    q_reflected: Vec<T>,
    delta_x: Vec<T>,
    previous_y: DualSnapshot<T>,
    inner: u32,
}

impl<T: Real> SplitEngine<T> {
    /// Loads the scaled constraint matrix and the scaled, symmetric `Q`.
    pub(super) fn new(matrix: Csr<T>, quadratic: Csr<T>) -> Self {
        let (rows, cols) = (matrix.nrows(), matrix.ncols());
        let zeros = |len| vec![T::ZERO; len];
        Self {
            transpose: matrix.transpose(),
            matrix,
            quadratic,
            center: CenterVectors::with_capacity(rows, cols),
            x: zeros(cols),
            y: zeros(rows),
            w: zeros(cols),
            qw: zeros(cols),
            offset: zeros(cols),
            q_offset: zeros(cols),
            candidate_x: zeros(cols),
            candidate_y: zeros(rows),
            candidate_w: zeros(cols),
            candidate_qw: zeros(cols),
            reflected: zeros(cols),
            q_reflected: zeros(cols),
            delta_x: zeros(cols),
            previous_y: DualSnapshot::default(),
            inner: 0,
        }
    }

    fn step<const CAPTURE: bool>(&mut self, steps: Steps, record: bool) -> Movement {
        let weight: T = halpern_weight(self.inner + 1);
        let tau = T::from_f64(steps.primal);
        let beta = T::from_f64(steps.auxiliary);
        let shrink = T::ONE / (T::ONE + beta);
        let two = T::ONE + T::ONE;
        let mut movement = Movement {
            primal_sq: 0.0,
            dual_sq: 0.0,
            cross: 0.0,
            auxiliary_sq: 0.0,
            auxiliary_cross: 0.0,
        };

        for (col, x) in self.x.iter_mut().enumerate() {
            let old = *x;
            let gradient =
                self.center.objective[col] + self.qw[col] - self.transpose.row_dot(col, &self.y);
            let proximal = (old - tau * gradient)
                .max(self.center.var_lower[col])
                .min(self.center.var_upper[col]);

            let delta = proximal - old;
            self.reflected[col] = proximal + delta;
            *x = weight * (old + two * delta);

            if CAPTURE || record {
                self.candidate_x[col] = proximal;
            }

            if record {
                self.delta_x[col] = delta;
                movement.primal_sq += delta.to_f64().powi(2);
            }
        }

        self.quadratic
            .mul_vec(&self.reflected, &mut self.q_reflected);

        for col in 0..self.w.len() {
            // The auxiliary step on the full variable `w̄ + w`, written for
            // the correction: `w̄ = x̄ + o` and the full `2x⁺ − x` is
            // `x̄ + reflected`, so `x̄` cancels.
            let (w, qw) = (self.w[col], self.qw[col]);
            let next = shrink * (w + beta * (self.reflected[col] - self.offset[col]));
            let q_next = shrink * (qw + beta * (self.q_reflected[col] - self.q_offset[col]));
            self.w[col] = weight * (two * next - w);
            self.qw[col] = weight * (two * q_next - qw);

            if record {
                let (moved, q_moved) = ((next - w).to_f64(), (q_next - qw).to_f64());
                self.candidate_w[col] = next;
                self.candidate_qw[col] = q_next;
                movement.auxiliary_sq += moved * q_moved;
                movement.auxiliary_cross += self.delta_x[col].to_f64() * q_moved;
            }
        }

        self.previous_y.set(record.then_some(&self.y));

        let dual = DualPass {
            matrix: &self.matrix,
            reflected: &self.reflected,
            delta_x: &self.delta_x,
            lower: &self.center.row_lower,
            upper: &self.center.row_upper,
            center: &self.center.dual_center,
            sigma: T::from_f64(steps.dual),
            inv_sigma: T::from_f64(1.0 / steps.dual),
            weight,
            record,
        };
        (movement.dual_sq, movement.cross) =
            dual.run::<false>(0, &mut self.y, &mut self.candidate_y);
        self.inner += 1;

        movement
    }
}

impl<T: Real> Engine for SplitEngine<T> {
    fn recenter(&mut self, problem: &Centered<'_>) {
        // The controller moves `x̄` to the candidate, so the auxiliary center
        // follows to the candidate `w` when its offset absorbs the difference.
        self.quadratic
            .mul_vec(&self.candidate_x, &mut self.q_reflected);

        self.center.load(problem);

        for col in 0..self.offset.len() {
            self.offset[col] += self.candidate_w[col] - self.candidate_x[col];
            self.q_offset[col] += self.candidate_qw[col] - self.q_reflected[col];
            // The offset stays fixed until the next restart. Add Q o
            // once, in the same precision and order as the primal step.
            self.center.objective[col] += self.q_offset[col];
        }

        for values in [
            &mut self.x,
            &mut self.w,
            &mut self.qw,
            &mut self.candidate_x,
            &mut self.candidate_w,
            &mut self.candidate_qw,
        ] {
            values.fill(T::ZERO);
        }
        self.y.fill(T::ZERO);
        self.candidate_y.fill(T::ZERO);
        self.previous_y.set(None);
        self.inner = 0;
    }

    fn advance(
        &mut self,
        steps: Steps,
        iterations: u32,
    ) -> Pending<'_, Result<Movement, DeviceFailure>> {
        for _ in 1..iterations {
            self.step::<false>(steps, false);
        }
        Box::pin(core::future::ready(Ok(self.step::<false>(steps, true))))
    }

    #[cfg(feature = "hooks")]
    fn observed_step(&mut self, steps: Steps, record: bool, x: &mut [f64]) -> Option<Movement> {
        let movement = self.step::<true>(steps, record);

        copy_to_f64(&self.candidate_x, x);

        Some(movement)
    }

    fn read_candidate(&self, x: &mut [f64], y: &mut [f64]) {
        copy_to_f64(&self.candidate_x, x);
        copy_to_f64(&self.candidate_y, y);
    }

    fn read_displacement(&self, dx: &mut [f64], dy: &mut [f64]) -> bool {
        self.previous_y
            .displacement(&self.delta_x, &self.candidate_y, dx, dy)
    }

    fn auxiliary_drift_sq(&self) -> f64 {
        self.candidate_w
            .iter()
            .zip(&self.candidate_qw)
            .map(|(w, qw)| w.to_f64() * qw.to_f64())
            .sum::<f64>()
            .max(0.0)
    }
}

/// The quadratic weight `δ` of the split step and the step size `η` it
/// allows, on the scaled data.
pub(super) struct QuadraticWeight {
    matrix: Csr<f64>,
    transpose: Csr<f64>,
    quadratic: Csr<f64>,
    /// The power iteration's vector, reused as the next start.
    vector: Vec<f64>,
    // Both products are overwritten on every pass and reused across restarts.
    image: Vec<f64>,
    activity: Vec<f64>,
    /// `‖A‖₂` and `‖Q‖₂`.
    a_norm: f64,
    q_norm: f64,
    delta: f64,
    /// An estimate of `‖δQ + δ⁻¹AᵀA‖₂` at the current `δ`.
    norm: f64,
}

impl QuadraticWeight {
    /// Picks `δ₀ = argmin ‖δQ + δ⁻¹AᵀA‖₂` (eq. 26) by golden-section
    /// search on `log δ`.
    ///
    /// Since `λ(δ) ≥ max(δ‖Q‖, ‖A‖²/δ)` and `λ(δ) ≤ δ‖Q‖ + ‖A‖²/δ`, the
    /// minimum lies within a factor two of `‖A‖/√‖Q‖`, where the search
    /// starts, and `λ` is convex in `δ`, so the search finds it.
    pub(super) fn new(matrix: &Csr<f64>, quadratic: &Csr<f64>) -> Self {
        let mut weight = Self {
            transpose: matrix.transpose(),
            matrix: matrix.clone(),
            quadratic: quadratic.clone(),
            vector: start(matrix.ncols()),
            image: vec![0.; matrix.ncols()],
            activity: vec![0.; matrix.nrows()],
            a_norm: 0.0,
            q_norm: 0.0,
            delta: 1.0,
            norm: 0.0,
        };

        let mut vector = start(matrix.ncols());
        // These two only place the search and the weight target, so a
        // short iteration's estimate is enough.
        weight.a_norm = largest_eigenvalue(
            |v, out| {
                matrix.mul_vec(v, &mut weight.activity);
                weight.transpose.mul_vec(&weight.activity, out);
            },
            &mut vector,
            &mut weight.image,
            SEARCH_PASSES,
        )
        .unwrap_or_else(|last| last)
        .sqrt();
        vector.copy_from_slice(&weight.vector);
        weight.q_norm = largest_eigenvalue(
            |v, out| quadratic.mul_vec(v, out),
            &mut vector,
            &mut weight.image,
            SEARCH_PASSES,
        )
        .unwrap_or_else(|last| last);

        if weight.a_norm > 0.0 && weight.q_norm > 0.0 {
            let center = (weight.a_norm / weight.q_norm.sqrt()).ln();
            let golden = 0.5 * (5_f64.sqrt() - 1.0);
            let (mut low, mut high) = (
                center - core::f64::consts::LN_2,
                center + core::f64::consts::LN_2,
            );

            let mut evaluate = |log_delta: f64| weight.estimate(log_delta.exp(), SEARCH_PASSES);
            let mut left = high - golden * (high - low);
            let mut right = low + golden * (high - low);
            let (mut at_left, mut at_right) = (evaluate(left), evaluate(right));

            for _ in 2..SECTIONS {
                if at_left <= at_right {
                    high = right;
                    (right, at_right) = (left, at_left);
                    left = high - golden * (high - low);
                    at_left = evaluate(left);
                } else {
                    low = left;
                    (left, at_left) = (right, at_right);
                    right = low + golden * (high - low);
                    at_right = evaluate(right);
                }
            }
            weight.delta = (0.5 * (low + high)).exp();
        }

        weight.norm = weight
            .exact(weight.delta, FINAL_PASSES)
            .unwrap_or_else(|_| weight.bound(weight.delta));
        weight
    }

    /// `δ`.
    pub(super) fn delta(&self) -> f64 {
        self.delta
    }

    /// The step size `η = 0.99 / √‖δQ + δ⁻¹AᵀA‖₂` (eq. 24).
    pub(super) fn step(&self) -> f64 {
        if self.norm > 0.0 {
            STEP_FACTOR / self.norm.sqrt()
        } else {
            1.0
        }
    }

    /// Moves `δ` toward `δ* = √((‖A‖/√‖Q‖) ‖Δw‖_Q / ‖Δy‖)` (eq. 30), by a
    /// damped and limited geometric step (eq. 31), given the movements of
    /// the epoch that just ended, and re-estimates the norm. Returns whether
    /// `δ` changed.
    pub(super) fn update(&mut self, primal: f64, auxiliary: f64, dual: f64) -> bool {
        let floor = NEGLIGIBLE * primal;

        if !(auxiliary.is_finite() && dual.is_finite() && auxiliary > floor && dual > floor)
            || self.a_norm <= 0.0
            || self.q_norm <= 0.0
        {
            return false;
        }

        let target = (self.a_norm / self.q_norm.sqrt() * auxiliary / dual).sqrt();
        let moved = (self.delta.powf(1.0 - DELTA_DAMPING) * target.powf(DELTA_DAMPING))
            .clamp(self.delta / DELTA_LIMIT, self.delta * DELTA_LIMIT);

        if !moved.is_finite() || moved == self.delta {
            return false;
        }

        // `δ'Q + AᵀA/δ' ⪯ max(r, 1/r) (δQ + AᵀA/δ)` for `r = δ'/δ`: a safe
        // estimate when a short power iteration does not settle.
        let ratio = (moved / self.delta).max(self.delta / moved);
        self.norm = self
            .exact(moved, SEARCH_PASSES)
            .unwrap_or_else(|_| (ratio * self.norm).min(self.bound(moved)));
        self.delta = moved;
        true
    }

    /// The power iteration's estimate at `δ`, warm started, converged or not.
    fn estimate(&mut self, delta: f64, passes: usize) -> f64 {
        self.exact(delta, passes).unwrap_or_else(|last| last)
    }

    /// The norm at `δ` when the power iteration converges, else its last
    /// Rayleigh quotient as the error.
    fn exact(&mut self, delta: f64, passes: usize) -> Result<f64, f64> {
        largest_eigenvalue(
            |v, out| {
                self.matrix.mul_vec(v, &mut self.activity);
                self.transpose.mul_vec(&self.activity, out);

                // Fold Qv into the image one row at a time.
                for (i, value) in out.iter_mut().enumerate() {
                    *value = delta * self.quadratic.row_dot(i, v) + *value / delta;
                }
            },
            &mut self.vector,
            &mut self.image,
            passes,
        )
    }

    /// A bound on `‖δQ + δ⁻¹AᵀA‖₂` that needs no iteration.
    fn bound(&self, delta: f64) -> f64 {
        let a = super::scaling::spectral_bound(&self.matrix);
        delta * row_sum_bound(&self.quadratic) + a * a / delta
    }
}

/// The largest absolute row sum, which bounds the norm of a symmetric matrix.
fn row_sum_bound(q: &Csr<f64>) -> f64 {
    (0..q.nrows())
        .map(|row| q.row(row).1.iter().map(|value| value.abs()).sum::<f64>())
        .fold(0.0, f64::max)
}

/// A fixed pseudo-random start in `[-1, 1]`, so estimates are reproducible.
fn start(len: usize) -> Vec<f64> {
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    (0..len)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            #[allow(clippy::cast_precision_loss)]
            let unit = (state >> 11) as f64 / (1_u64 << 53) as f64;
            2.0 * unit - 1.0
        })
        .collect()
}

/// The largest eigenvalue of the symmetric positive semidefinite operator
/// `apply`, by power iteration from `vector`, which is left at the last
/// iterate. Fails with the last Rayleigh quotient when `passes` run out
/// before the eigen-residual falls below `POWER_TOLERANCE` of it.
fn largest_eigenvalue(
    mut apply: impl FnMut(&[f64], &mut [f64]),
    vector: &mut [f64],
    image: &mut [f64],
    passes: usize,
) -> Result<f64, f64> {
    let mut estimate = 0.0;

    for _ in 0..passes {
        let length = norm(vector);

        if length == 0.0 || !length.is_finite() {
            return Ok(0.0);
        }

        for value in vector.iter_mut() {
            *value /= length;
        }
        apply(vector, image);
        estimate = vector
            .iter()
            .zip(image.iter())
            .map(|(v, u)| v * u)
            .sum::<f64>();

        let residual = vector
            .iter()
            .zip(image.iter())
            .map(|(v, u)| (u - estimate * v).powi(2))
            .sum::<f64>()
            .sqrt();
        vector.copy_from_slice(image);

        if residual <= POWER_TOLERANCE * estimate {
            return Ok(estimate.max(0.0));
        }
    }

    Err(estimate.max(0.0))
}

#[cfg(test)]
mod tests {
    use super::super::engine::block_on;
    use super::super::engine::testing::{Random, Vectors};
    use super::*;

    #[test]
    fn split_displacement_keeps_the_null_direction_even_without_rows() {
        fn check<T: Real>(rows: usize) {
            // Both Q and A annihilate (1, 1). The two conflicting rows
            // have opposite price increments and cancel in Aᵀy.
            let quadratic =
                Csr::from_triplets(2, 2, [(0, 0, 1.0), (0, 1, -1.0), (1, 0, -1.0), (1, 1, 1.0)])
                    .unwrap();

            let entries = (0..rows).flat_map(|i| [(i, 0, 1.0), (i, 1, -1.0)]);
            let matrix = Csr::from_triplets(rows, 2, entries).unwrap();
            let mut engine = SplitEngine::<T>::new(matrix.cast(), quadratic.cast());
            let problem = Centered {
                objective: &[-2.0; 2],
                row_lower: &[2.0, f64::NEG_INFINITY][..rows],
                row_upper: &[f64::INFINITY, -2.0][..rows],
                var_lower: &[f64::NEG_INFINITY; 2],
                var_upper: &[f64::INFINITY; 2],
                dual_center: &[1.0, -1.0][..rows],
                cone_shift: &[],
            };

            let steps = Steps {
                primal: 0.25,
                dual: 0.5,
                auxiliary: 0.5,
            };

            let (mut dx, mut dy) = ([0.0; 2], vec![0.0; rows]);
            engine.recenter(&problem);
            block_on(engine.advance(steps, 3)).unwrap();
            assert!(engine.read_displacement(&mut dx, &mut dy));
            assert_eq!(dx, [0.5; 2]);
            assert_eq!(dy, &[1.0, -1.0][..rows]);
            engine.step::<false>(steps, false);
            assert!(!engine.read_displacement(&mut dx, &mut dy));
            block_on(engine.advance(steps, 1)).unwrap();
            assert!(engine.read_displacement(&mut dx, &mut dy));
            engine.recenter(&problem);
            assert!(!engine.read_displacement(&mut dx, &mut dy));
        }

        for rows in [0, 2] {
            check::<f32>(rows);
            check::<f64>(rows);
        }
    }

    #[cfg(feature = "hooks")]
    #[test]
    fn split_hooks_see_intermediate_candidates_without_recording_movement() {
        fn check<T: Real>() {
            const ROWS: usize = 4;
            const COLS: usize = 7;

            let mut random = Random(21);
            let matrix = random.matrix(ROWS, COLS, 3);
            let quadratic = gram(&mut random, 5, COLS);
            let mut observed = SplitEngine::<T>::new(matrix.cast(), quadratic.cast());
            let mut control = SplitEngine::<T>::new(matrix.cast(), quadratic.cast());
            let data = Vectors::random(&mut random, ROWS, COLS);
            observed.recenter(&data.centered());
            control.recenter(&data.centered());

            let steps = Steps {
                primal: 0.1,
                dual: 0.2,
                auxiliary: 0.1,
            };

            let mut candidate = [0.0; COLS];
            let mut expected = [0.0; COLS];
            let mut dual = [0.0; ROWS];

            for iteration in 1..=6 {
                observed
                    .observed_step(steps, iteration % 3 == 0, &mut candidate)
                    .unwrap();
                block_on(control.advance(steps, 1)).unwrap();
                control.read_candidate(&mut expected, &mut dual);
                assert_eq!(candidate, expected);
            }
        }

        check::<f32>();
        check::<f64>();
    }

    /// A random positive semidefinite `BᵀB`, singular when `rank < cols`.
    fn gram(random: &mut Random, rank: usize, cols: usize) -> Csr<f64> {
        let factor = random.matrix(rank, cols, 3);
        let dense: Vec<Vec<f64>> = (0..cols)
            .map(|i| {
                (0..cols)
                    .map(|j| {
                        (0..rank)
                            .map(|k| {
                                let entry = |col: usize| {
                                    let (cols, values) = factor.row(k);
                                    cols.iter()
                                        .zip(values)
                                        .filter(|&(&c, _)| c as usize == col)
                                        .map(|(_, v)| v)
                                        .sum::<f64>()
                                };
                                entry(i) * entry(j)
                            })
                            .sum()
                    })
                    .collect()
            })
            .collect();

        let entries = (0..cols)
            .flat_map(|i| (0..cols).map(move |j| (i, j)))
            .filter(|&(i, j)| dense[i][j] != 0.0)
            .map(|(i, j)| (i, j, dense[i][j]));
        Csr::from_triplets(cols, cols, entries.collect::<Vec<_>>()).unwrap()
    }

    fn dot(a: &[f64], b: &[f64]) -> f64 {
        a.iter().zip(b).map(|(a, b)| a * b).sum()
    }

    /// One split step is a proximal-point step in the metric `P` of the
    /// module documentation, so with `η²‖δQ + δ⁻¹AᵀA‖ < 1` it is firmly
    /// nonexpansive in the seminorm `P` defines, even when `τ‖Q‖` is far
    /// above the cap a linearized gradient step needs:
    /// `‖Tu − Tv‖²_P + ‖(I − T)u − (I − T)v‖²_P ≤ ‖u − v‖²_P`.
    #[test]
    fn one_split_step_is_firmly_nonexpansive_in_its_metric() {
        let (rows, cols) = (13, 17);
        let mut random = Random(0x0005_EED5_A11E);
        let matrix = random.matrix(rows, cols, 3);
        let quadratic = gram(&mut random, 9, cols);
        let weight = QuadraticWeight::new(&matrix, &quadratic);
        let (eta, delta, omega) = (weight.step(), weight.delta(), 0.3);
        let steps = Steps {
            primal: eta / omega,
            dual: eta * omega / delta,
            auxiliary: eta * delta * omega,
        };
        assert!(
            steps.primal * weight.q_norm > 1.0,
            "the test must exceed the old cap"
        );
        let mut engine = SplitEngine::<f64>::new(matrix.clone(), quadratic.clone());
        let product = |m: &Csr<f64>, v: &[f64], len: usize| {
            let mut out = vec![0.0; len];
            m.mul_vec(v, &mut out);
            out
        };

        // ‖(x, w, y)‖²_P.
        let metric_sq = |x: &[f64], w: &[f64], y: &[f64]| {
            let (qw, ax) = (product(&quadratic, w, cols), product(&matrix, x, rows));
            dot(x, x) / steps.primal + dot(w, &qw) / steps.auxiliary + dot(y, y) / steps.dual
                - 2.0 * dot(x, &qw)
                + 2.0 * dot(y, &ax)
        };

        let less =
            |a: &[f64], b: &[f64]| -> Vec<f64> { a.iter().zip(b).map(|(a, b)| a - b).collect() };

        for pair in 0..200 {
            let vectors = Vectors::random(&mut random, rows, cols);
            engine.recenter(&vectors.centered());
            engine.offset.fill(0.0);
            engine.q_offset.fill(0.0);
            let mut apply = |x: &[f64], w: &[f64], y: &[f64]| {
                engine.x.copy_from_slice(x);
                engine.w.copy_from_slice(w);
                engine.qw = product(&quadratic, w, cols);
                engine.y.copy_from_slice(y);
                engine.inner = 0;
                let movement = engine.step::<false>(steps, true);
                let tx = engine.candidate_x.clone();
                let tw = engine.candidate_w.clone();
                let ty = engine.candidate_y.clone();
                // The maintained product agrees with a fresh one.
                let fresh = product(&quadratic, &tw, cols);

                for (kept, fresh) in engine.candidate_qw.iter().zip(&fresh) {
                    assert!((kept - fresh).abs() <= 1e-12 * (1.0 + fresh.abs()));
                }

                (tx, tw, ty, movement)
            };

            let spread = if pair % 2 == 0 { 2.0 } else { 1e-3 };
            let mut point =
                |len: usize| -> Vec<f64> { (0..len).map(|_| 2.0 * random.symmetric()).collect() };
            let (ux, uw, uy) = (point(cols), point(cols), point(rows));
            let mut near = |u: &[f64]| -> Vec<f64> {
                u.iter().map(|u| u + spread * random.symmetric()).collect()
            };
            let (vx, vw, vy) = (near(&ux), near(&uw), near(&uy));
            let (tux, tuw, tuy, movement) = apply(&ux, &uw, &uy);
            let (tvx, tvw, tvy, _) = apply(&vx, &vw, &vy);

            // The movement the controller reads is the P-norm of T(u) − u.
            let (mx, mw, my) = (less(&tux, &ux), less(&tuw, &uw), less(&tuy, &uy));
            let measured = movement.primal_sq / steps.primal
                + movement.auxiliary_sq / steps.auxiliary
                + movement.dual_sq / steps.dual
                - 2.0 * movement.auxiliary_cross
                + 2.0 * movement.cross;

            let expected = metric_sq(&mx, &mw, &my);
            assert!((measured - expected).abs() <= 1e-9 * (1.0 + expected.abs()));

            let (dx, dw, dy) = (less(&ux, &vx), less(&uw, &vw), less(&uy, &vy));
            let (ex, ew, ey) = (less(&tux, &tvx), less(&tuw, &tvw), less(&tuy, &tvy));
            let (rx, rw, ry) = (less(&dx, &ex), less(&dw, &ew), less(&dy, &ey));
            let apart = metric_sq(&dx, &dw, &dy);
            assert!(apart >= 0.0, "the metric must be positive semidefinite");
            assert!(
                metric_sq(&ex, &ew, &ey) + metric_sq(&rx, &rw, &ry)
                    <= apart + 1e-10 * (1.0 + apart),
                "pair {pair}"
            );
        }
    }

    /// Recentering at the candidate moves the anchor and nothing else: the
    /// next step from the new center is the step a fresh engine takes from
    /// the candidate written out in full, including the auxiliary variable,
    /// whose center the engine keeps as an offset from the primal one.
    #[test]
    fn recentering_prices_the_offset_once_for_each_new_objective() {
        fn check<T: Real>() {
            let matrix = Csr::<f64>::from_triplets(0, 2, []).unwrap();
            let q =
                Csr::from_triplets(2, 2, [(0, 0, 2.), (0, 1, 1.), (1, 0, 1.), (1, 1, 2.)]).unwrap();
            let mut engine = SplitEngine::<T>::new(matrix.cast(), q.cast());
            let vectors = Vectors::random(&mut Random(0x5EED), 0, 2);
            let problem = vectors.centered();

            // The new auxiliary center differs by (1,0), priced at (2,1).
            engine.candidate_x.fill(T::ONE);
            engine
                .candidate_w
                .copy_from_slice(&[T::from_f64(2.), T::ONE]);
            engine
                .candidate_qw
                .copy_from_slice(&[5., 4.].map(T::from_f64));
            for c in [[3., 6.], [-2., -1.], [3., 6.]] {
                let problem = Centered {
                    objective: &c,
                    ..problem
                };
                engine.recenter(&problem);
                assert_eq!(
                    engine.center.objective,
                    [c[0] + 2., c[1] + 1.].map(T::from_f64)
                );
                assert_eq!(engine.offset, [T::ONE, T::ZERO]);
                assert_eq!(engine.q_offset, [T::from_f64(2.), T::ONE]);
            }
        }

        check::<f32>();
        check::<f64>();
    }

    #[test]
    fn recentering_keeps_the_auxiliary_variable() {
        let (rows, cols) = (11, 14);
        let mut random = Random(0xC0FF_EE00_5EED);
        let matrix = random.matrix(rows, cols, 3);
        let quadratic = gram(&mut random, 6, cols);
        let steps = Steps {
            primal: 0.3,
            dual: 0.2,
            auxiliary: 0.7,
        };

        let vectors = Vectors::random(&mut random, rows, cols);
        let mut moving = SplitEngine::<f64>::new(matrix.clone(), quadratic.clone());
        let buffers = |engine: &SplitEngine<f64>| {
            [
                &engine.center.objective,
                &engine.center.var_lower,
                &engine.center.var_upper,
                &engine.center.row_lower,
                &engine.center.row_upper,
                &engine.center.dual_center,
            ]
            .map(|v| v.as_ptr())
        };
        let initial = buffers(&moving);
        moving.recenter(&vectors.centered());

        // Two epochs, so the second recentering already carries an offset.
        let mut center_x = vec![0.0; cols];

        let mut center_y = vec![0.0; rows];

        for epoch in 0..2 {
            block_on(moving.advance(steps, 5 + epoch)).unwrap();
            let (mut dx, mut dy) = (vec![0.0; cols], vec![0.0; rows]);
            moving.read_candidate(&mut dx, &mut dy);
            // The full auxiliary candidate in the original frame.
            let full_w: Vec<f64> = (0..cols)
                .map(|col| center_x[col] + moving.offset[col] + moving.candidate_w[col])
                .collect();

            for (c, d) in center_x.iter_mut().zip(&dx) {
                *c += d;
            }

            for (c, d) in center_y.iter_mut().zip(&dy) {
                *c += d;
            }
            let shifted = shifted(&vectors, &matrix, &quadratic, &center_x, &center_y);
            moving.recenter(&shifted.centered());
            assert_eq!(initial, buffers(&moving));
            block_on(moving.advance(steps, 1)).unwrap();

            let mut fresh = SplitEngine::<f64>::new(matrix.clone(), quadratic.clone());
            fresh.recenter(&vectors.centered());
            fresh.x.copy_from_slice(&center_x);
            fresh.y.copy_from_slice(&center_y);
            fresh.w.copy_from_slice(&full_w);
            quadratic.mul_vec(&full_w, &mut fresh.qw);
            fresh.inner = 0;
            fresh.step::<false>(steps, true);

            for col in 0..cols {
                let found = center_x[col] + moving.candidate_x[col];
                assert!(
                    (found - fresh.candidate_x[col]).abs() < 1e-12,
                    "epoch {epoch}, x {col}"
                );
                let found = center_x[col] + moving.offset[col] + moving.candidate_w[col];
                assert!(
                    (found - fresh.candidate_w[col]).abs() < 1e-12,
                    "epoch {epoch}, w {col}"
                );
            }

            for row in 0..rows {
                let found = center_y[row] + moving.candidate_y[row];
                assert!(
                    (found - fresh.candidate_y[row]).abs() < 1e-12,
                    "epoch {epoch}, y {row}"
                );
            }

            // Continue from the anchor, as after a restart.
            moving.recenter(&shifted.centered());
            assert_eq!(initial, buffers(&moving));
        }
    }

    /// The problem vectors of `vectors` around a center `(x, y)`, with the
    /// quadratic's gradient `Q x` added to the objective.
    fn shifted(
        vectors: &Vectors,
        matrix: &Csr<f64>,
        quadratic: &Csr<f64>,
        x: &[f64],
        y: &[f64],
    ) -> Vectors {
        let mut around = vectors.around(matrix, x, y);

        let mut qx = vec![0.0; x.len()];
        quadratic.mul_vec(x, &mut qx);
        around.add_to_objective(&qx);
        around
    }

    /// `δ₀` minimizes `‖δQ + δ⁻¹AᵀA‖`, the step it gives keeps
    /// `η²‖δQ + δ⁻¹AᵀA‖ ≤ 0.99²`, and an update moves `δ` by at most
    /// `κ_δ`, toward the balancing target, and not at all without movement.
    #[test]
    fn the_quadratic_weight_minimizes_the_norm_and_moves_within_its_limit() {
        let mut random = Random(0xDE17_A5EED);
        let matrix = random.matrix(15, 12, 3);
        let quadratic = gram(&mut random, 12, 12);
        let mut weight = QuadraticWeight::new(&matrix, &quadratic);
        let delta = weight.delta();
        let mut probe = QuadraticWeight::new(&matrix, &quadratic);
        let at = |probe: &mut QuadraticWeight, delta: f64| probe.exact(delta, 100_000).unwrap();
        let best = at(&mut probe, delta);

        for factor in [0.5, 0.8, 0.95, 1.05, 1.25, 2.0] {
            assert!(
                best <= at(&mut probe, delta * factor) * (1.0 + 1e-3),
                "{factor}"
            );
        }

        assert!(weight.step().powi(2) * best <= STEP_FACTOR.powi(2) * (1.0 + 1e-3));

        assert!(!weight.update(1.0, 0.0, 1.0), "no auxiliary movement");
        assert!(!weight.update(1.0, 1.0, 1e-12), "no dual movement");
        assert_eq!(weight.delta(), delta);

        // A large auxiliary movement pulls δ up, a large dual one down.
        assert!(weight.update(1.0, 1e6, 1.0));
        assert!((weight.delta() / delta - DELTA_LIMIT).abs() < 1e-12);
        let up = weight.delta();
        assert!(weight.update(1.0, 1.0, 1e6));
        assert!((up / weight.delta() - DELTA_LIMIT).abs() < 1e-12);
        let now = weight.delta();
        assert!(weight.step().powi(2) * at(&mut probe, now) <= STEP_FACTOR.powi(2) * (1.0 + 1e-3));
    }
}
