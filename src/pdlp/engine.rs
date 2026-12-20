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

#[cfg(feature = "threads")]
use rayon::prelude::*;

use core::future::Future;
use core::pin::Pin;

use super::SettingsError;
use crate::scalar::Real;
use crate::sparse::Csr;

/// The scaled problem vectors relative to a center `(x̄, ȳ)`, in `f64`.
pub(crate) struct Centered<'a> {
    /// `c + Q x̄ − Aᵀȳ`.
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
    /// `A x̄ + b` on the cone rows, empty for a problem without cones.
    pub(crate) cone_shift: &'a [f64],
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

/// A value an engine may have to wait for its device to produce.
pub(crate) type Pending<'a, T> = Pin<Box<dyn Future<Output = T> + 'a>>;

/// Runs a future to completion on the calling thread.
///
/// # Panics
///
/// On `wasm32`, where a thread cannot wait, if the future is not complete
/// when first polled.
pub(crate) fn block_on<F: Future>(future: F) -> F::Output {
    use core::task::{Context, Poll, Waker};

    let mut future = core::pin::pin!(future);
    #[cfg(not(target_family = "wasm"))]
    {
        struct Unpark(std::thread::Thread);

        impl std::task::Wake for Unpark {
            fn wake(self: std::sync::Arc<Self>) {
                self.0.unpark();
            }
        }

        let waker = Waker::from(std::sync::Arc::new(Unpark(std::thread::current())));
        let mut context = Context::from_waker(&waker);

        loop {
            if let Poll::Ready(output) = future.as_mut().poll(&mut context) {
                return output;
            }

            std::thread::park();
        }
    }
    #[cfg(target_family = "wasm")]
    match future
        .as_mut()
        .poll(&mut Context::from_waker(Waker::noop()))
    {
        Poll::Ready(output) => output,
        Poll::Pending => panic!("waiting for a device would block; use the async methods"),
    }
}

/// `Send`, except in a browser, where GPU handles belong to one thread.
#[cfg(not(target_family = "wasm"))]
pub(crate) trait MaybeSend: Send {}

#[cfg(not(target_family = "wasm"))]
impl<T: Send> MaybeSend for T {}
#[cfg(target_family = "wasm")]
pub(crate) trait MaybeSend {}
#[cfg(target_family = "wasm")]
impl<T> MaybeSend for T {}

/// Restarted reflected Halpern PDHG on one device or a grid.
///
/// The engine keeps a current correction `z`, anchored at the origin, and
/// the candidate `T(z)` produced by the most recent call to
/// [`advance`](Engine::advance).
pub(crate) trait Engine: MaybeSend {
    /// Replaces the problem vectors and restarts the correction at zero.
    fn recenter(&mut self, problem: &Centered<'_>);

    /// Runs `iterations >= 1` steps and reports the movement of the last one,
    /// whose PDHG output becomes the candidate.
    ///
    /// This is the one place an engine waits for its device, and in a
    /// browser that wait cannot block, so the result is a future. A host
    /// engine returns one that is already complete.
    fn advance(
        &mut self,
        steps: Steps,
        iterations: u32,
    ) -> Pending<'_, Result<Movement, DeviceFailure>>;

    /// Optionally combine the initial movement measurement with the first
    /// checked batch. The host never inspects the initial candidate in this
    /// case. Engines that gain nothing from batching return `None`.
    fn advance_epoch(
        &mut self,
        _steps: Steps,
        _following: u32,
    ) -> Option<Pending<'_, Result<[Movement; 2], DeviceFailure>>> {
        None
    }

    /// Capture the projected primal on a CPU step without scheduling a
    /// residual check. Accelerators retain their normal batched readback.
    #[cfg(feature = "hooks")]
    fn observed_step(&mut self, _steps: Steps, _record: bool, _x: &mut [f64]) -> Option<Movement> {
        None
    }

    /// Copies the candidate correction out, in scaled coordinates.
    fn read_candidate(&self, x: &mut [f64], y: &mut [f64]);
}

/// A row can span several devices. Its partial products must be added
/// before the nonlinear projection in either pass.
pub(super) trait RowProduct<T>: Sync + MaybeSend {
    fn row_dot(&self, row: usize, vector: &[T]) -> T;
}

impl<T: Real> RowProduct<T> for Csr<T> {
    fn row_dot(&self, row: usize, vector: &[T]) -> T {
        Csr::row_dot(self, row, vector)
    }
}

/// The primal half of a step: what it reads and the sizes it steps by.
struct PrimalPass<'a, T, M> {
    transpose: &'a M,
    y: &'a [T],
    objective: &'a [T],
    lower: &'a [T],
    upper: &'a [T],
    tau: T,
    /// The Halpern weight of this step.
    weight: T,
    record: bool,
}

impl<T: Real, M: RowProduct<T>> PrimalPass<'_, T, M> {
    /// Updates the variables starting at `first`, one per element of the
    /// slices, and returns their share of `‖Δx‖²`.
    fn run<const CAPTURE: bool>(
        &self,
        first: usize,
        x: &mut [T],
        reflected: &mut [T],
        candidate: &mut [T],
        delta: &mut [T],
    ) -> f64 {
        let two = T::ONE + T::ONE;
        let mut primal_sq = 0.0;

        for (offset, x) in x.iter_mut().enumerate() {
            let col = first + offset;
            let old = *x;
            let gradient = self.objective[col] - self.transpose.row_dot(col, self.y);
            let proximal = (old - self.tau * gradient)
                .max(self.lower[col])
                .min(self.upper[col]);

            let mirrored = two * proximal - old;
            reflected[offset] = mirrored;
            *x = self.weight * mirrored;

            if CAPTURE || self.record {
                candidate[offset] = proximal;
            }

            if self.record {
                let moved = proximal - old;
                delta[offset] = moved;
                primal_sq += moved.to_f64() * moved.to_f64();
            }
        }

        primal_sq
    }
}

/// The dual half of a step: what it reads and the sizes it steps by.
struct DualPass<'a, T, M> {
    matrix: &'a M,
    /// The reflected primal point `2x̂ − x`.
    reflected: &'a [T],
    delta_x: &'a [T],
    lower: &'a [T],
    upper: &'a [T],
    center: &'a [T],
    sigma: T,
    inv_sigma: T,
    /// The Halpern weight of this step.
    weight: T,
    record: bool,
}

impl<T: Real, M: RowProduct<T>> DualPass<'_, T, M> {
    /// Updates the rows starting at `first`, one per element of the slices,
    /// and returns their shares of `‖Δy‖²` and `Δyᵀ A Δx`.
    fn run(&self, first: usize, y: &mut [T], candidate: &mut [T]) -> (f64, f64) {
        let two = T::ONE + T::ONE;
        let (mut dual_sq, mut cross) = (0.0, 0.0);

        for (offset, y) in y.iter_mut().enumerate() {
            let row = first + offset;
            let old = *y;
            let center = self.center[row];
            let activity = self.matrix.row_dot(row, self.reflected);
            // The dual proximal step, written for the full multiplier
            // `center + y`. A row whose target lies within its bounds gets a
            // full multiplier of exactly zero, so a row with no bound on one
            // side can never get a multiplier of the matching sign. Otherwise
            // the multiplier moves by the violation of the bound it hit;
            // forming `activity − bound` directly keeps that violation
            // accurate when `y/σ` dwarfs it.
            let target = activity - (center + old) * self.inv_sigma;
            let projected = target.max(self.lower[row]).min(self.upper[row]);
            let proximal = if projected == target {
                -center
            } else {
                old - self.sigma * (activity - projected)
            };
            *y = self.weight * (two * proximal - old);

            if self.record {
                let moved = (proximal - old).to_f64();
                candidate[offset] = proximal;
                dual_sq += moved * moved;
                cross += moved * self.matrix.row_dot(row, self.delta_x).to_f64();
            }
        }

        (dual_sq, cross)
    }
}

/// The Halpern weight `k / (k + 1)` of step `k`, counted from one after a
/// recentering. The anchor is the origin, so its term vanishes.
pub(crate) fn halpern_weight<T: Real>(step: u32) -> T {
    let k = f64::from(step);
    T::from_f64(k / (k + 1.0))
}

/// The length of the blocks that split `len` elements among the threads of
/// `pool`, one block each.
#[cfg(feature = "threads")]
fn block_len(pool: &rayon::ThreadPool, len: usize) -> usize {
    len.div_ceil(pool.current_num_threads()).max(1)
}

/// Who runs the two passes of a step.
enum Workers {
    /// The calling thread.
    One,
    /// A pool that splits each pass into one contiguous block per thread.
    /// The split is fixed, so a solve is reproducible for a given count.
    #[cfg(feature = "threads")]
    Pool {
        pool: std::sync::Arc<rayon::ThreadPool>,
        primal: Vec<f64>,
        dual: Vec<(f64, f64)>,
    },
}

/// The reference engine: safe Rust on the host.
///
/// Each step is two fused passes. The first walks the columns, computing
/// `Aᵀy` row by row on the transpose and updating `x` in the same loop; the
/// second walks the rows the same way for `y`. Reductions accumulate in
/// `f64` regardless of `T`. With the `threads` feature, each pass can be
/// split across a thread pool.
pub(crate) struct CpuEngine<T, M = Csr<T>> {
    matrix: M,
    transpose: M,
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
    workers: Workers,
    /// Steps taken since the last recentering.
    inner: u32,
}

pub(super) fn cast<T: Real>(values: &[f64]) -> Vec<T> {
    values.iter().map(|&v| T::from_f64(v)).collect()
}

impl<T: Real> CpuEngine<T> {
    /// Loads the scaled matrix, to iterate on `threads >= 1` threads. The
    /// engine is unusable until the first [`recenter`](Engine::recenter)
    /// supplies the problem vectors.
    ///
    /// # Errors
    ///
    /// Fails when more than one thread is asked for and this build has no
    /// thread pool or the pool cannot start.
    pub(crate) fn new(scaled_matrix: &Csr<f64>, threads: usize) -> Result<Self, SettingsError> {
        let matrix: Csr<T> = scaled_matrix.cast();
        let transpose = matrix.transpose();
        Self::with_matrices(scaled_matrix, matrix, transpose, threads)
    }
}

impl<T: Real, M: RowProduct<T>> CpuEngine<T, M> {
    pub(super) fn with_matrices(
        scaled_matrix: &Csr<f64>,
        matrix: M,
        transpose: M,
        threads: usize,
    ) -> Result<Self, SettingsError> {
        let workers = match threads {
            1 => Workers::One,
            #[cfg(feature = "threads")]
            threads => Workers::Pool {
                pool: std::sync::Arc::new(
                    rayon::ThreadPoolBuilder::new()
                        .num_threads(threads)
                        .build()
                        .map_err(|_| SettingsError::ThreadsUnavailable)?,
                ),
                primal: Vec::new(),
                dual: Vec::new(),
            },
            #[cfg(not(feature = "threads"))]
            _ => return Err(SettingsError::ThreadsUnavailable),
        };

        let (rows, cols) = (scaled_matrix.nrows(), scaled_matrix.ncols());
        Ok(Self {
            transpose,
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
            workers,
            inner: 0,
        })
    }

    /// One step. When `record` is set, the PDHG output is stored as the
    /// candidate and its movement is measured.
    fn step<const CAPTURE: bool>(&mut self, steps: Steps, record: bool) -> Movement {
        let weight = halpern_weight(self.inner + 1);

        let primal = PrimalPass {
            transpose: &self.transpose,
            y: &self.y,
            objective: &self.objective,
            lower: &self.var_lower,
            upper: &self.var_upper,
            tau: T::from_f64(steps.primal),
            weight,
            record,
        };
        let primal_sq = match &mut self.workers {
            Workers::One => primal.run::<CAPTURE>(
                0,
                &mut self.x,
                &mut self.reflected,
                &mut self.candidate_x,
                &mut self.delta_x,
            ),
            #[cfg(feature = "threads")]
            Workers::Pool {
                pool, primal: sums, ..
            } => {
                let block = block_len(pool, self.x.len());
                let parts = self
                    .x
                    .par_chunks_mut(block)
                    .zip(self.reflected.par_chunks_mut(block))
                    .zip(self.candidate_x.par_chunks_mut(block))
                    .zip(self.delta_x.par_chunks_mut(block))
                    .enumerate()
                    .map(|(index, (((x, reflected), candidate), delta))| {
                        primal.run::<CAPTURE>(index * block, x, reflected, candidate, delta)
                    });

                if record {
                    parts.collect_into_vec(sums);
                } else {
                    parts.for_each(drop);

                    sums.clear();
                }
                sums.iter().sum()
            }
        };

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
        let (dual_sq, cross) = match &mut self.workers {
            Workers::One => dual.run(0, &mut self.y, &mut self.candidate_y),
            #[cfg(feature = "threads")]
            Workers::Pool {
                pool, dual: sums, ..
            } => {
                let block = block_len(pool, self.y.len());
                let parts = self
                    .y
                    .par_chunks_mut(block)
                    .zip(self.candidate_y.par_chunks_mut(block))
                    .enumerate()
                    .map(|(index, (y, candidate))| dual.run(index * block, y, candidate));

                if record {
                    parts.collect_into_vec(sums);
                } else {
                    parts.for_each(drop);

                    sums.clear();
                }

                sums.iter()
                    .fold((0.0, 0.0), |sum, part| (sum.0 + part.0, sum.1 + part.1))
            }
        };

        self.inner += 1;

        Movement {
            primal_sq,
            dual_sq,
            cross,
        }
    }
}

impl<T: Real, M: RowProduct<T> + Send> CpuEngine<T, M> {
    // Enter the session pool once per batch. A hook observes a single step
    // at a time and runs on the caller after both passes have joined.
    fn batch<const CAPTURE: bool>(
        &mut self,
        steps: Steps,
        iterations: u32,
        record: bool,
    ) -> Movement {
        let run = |engine: &mut Self| {
            for _ in 1..iterations {
                engine.step::<false>(steps, false);
            }
            engine.step::<CAPTURE>(steps, record)
        };

        #[cfg(feature = "threads")]
        if let Workers::Pool { pool, .. } = &self.workers {
            let pool = pool.clone();
            return pool.install(|| run(self));
        }
        run(self)
    }
}

impl<T: Real, M: RowProduct<T> + Send> Engine for CpuEngine<T, M> {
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

    fn advance(
        &mut self,
        steps: Steps,
        iterations: u32,
    ) -> Pending<'_, Result<Movement, DeviceFailure>> {
        Box::pin(core::future::ready(Ok(
            self.batch::<false>(steps, iterations, true)
        )))
    }

    #[cfg(feature = "hooks")]
    fn observed_step(&mut self, steps: Steps, record: bool, x: &mut [f64]) -> Option<Movement> {
        let movement = self.batch::<true>(steps, 1, record);

        for (out, value) in x.iter_mut().zip(&self.candidate_x) {
            *out = value.to_f64();
        }

        Some(movement)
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

/// Fixed pseudo-random engine inputs, shared by the engine tests.
#[cfg(test)]
pub(crate) mod testing {
    use super::Centered;
    use crate::sparse::Csr;

    /// A small linear congruential generator, so the test data is fixed.
    pub(crate) struct Random(pub(crate) u64);

    impl Random {
        pub(crate) fn unit(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            #[allow(clippy::cast_precision_loss)]
            let unit = (self.0 >> 11) as f64 / (1_u64 << 53) as f64;
            unit
        }

        pub(crate) fn symmetric(&mut self) -> f64 {
            2.0 * self.unit() - 1.0
        }

        pub(crate) fn below(&mut self, bound: usize) -> usize {
            #[allow(
                clippy::cast_possible_truncation,
                clippy::cast_sign_loss,
                clippy::cast_precision_loss
            )]
            let index = (self.unit() * bound as f64) as usize;
            index.min(bound - 1)
        }

        /// Bounds around `center`: two-sided, one-sided, free or fixed.
        pub(crate) fn bounds(&mut self, center: f64) -> (f64, f64) {
            let (below, above) = (center - self.unit(), center + self.unit());

            match self.below(5) {
                0 => (f64::NEG_INFINITY, above),
                1 => (below, f64::INFINITY),
                2 => (f64::NEG_INFINITY, f64::INFINITY),
                3 => (center, center),
                _ => (below, above),
            }
        }
    }

    /// Problem vectors relative to some center, owned.
    pub(crate) struct Vectors {
        objective: Vec<f64>,
        rows: (Vec<f64>, Vec<f64>),
        vars: (Vec<f64>, Vec<f64>),
        dual_center: Vec<f64>,
    }

    impl Vectors {
        pub(crate) fn random(random: &mut Random, rows: usize, cols: usize) -> Self {
            Self {
                objective: (0..cols).map(|_| random.symmetric()).collect(),
                rows: (0..rows)
                    .map(|_| {
                        let center = 0.3 * random.symmetric();
                        random.bounds(center)
                    })
                    .unzip(),
                vars: (0..cols).map(|_| random.bounds(0.0)).unzip(),
                dual_center: (0..rows)
                    .map(|row| {
                        if row % 3 == 0 {
                            0.0
                        } else {
                            random.symmetric()
                        }
                    })
                    .collect(),
            }
        }

        /// The same vectors relative to a center moved by `(x, y)`.
        ///
        /// The PDHG operator they define, applied at the origin, is the one
        /// `self` defines applied at `(x, y)`, minus `(x, y)`.
        pub(crate) fn around(&self, matrix: &Csr<f64>, x: &[f64], y: &[f64]) -> Self {
            let mut activity = vec![0.0; matrix.nrows()];
            matrix.mul_vec(x, &mut activity);
            let mut pricing = vec![0.0; matrix.ncols()];
            matrix.transpose().mul_vec(y, &mut pricing);
            let less = |values: &[f64], shift: &[f64]| -> Vec<f64> {
                values.iter().zip(shift).map(|(v, s)| v - s).collect()
            };

            Self {
                objective: less(&self.objective, &pricing),
                rows: (less(&self.rows.0, &activity), less(&self.rows.1, &activity)),
                vars: (less(&self.vars.0, x), less(&self.vars.1, x)),
                dual_center: self.dual_center.iter().zip(y).map(|(c, y)| c + y).collect(),
            }
        }

        pub(crate) fn centered(&self) -> Centered<'_> {
            Centered {
                objective: &self.objective,
                row_lower: &self.rows.0,
                row_upper: &self.rows.1,
                var_lower: &self.vars.0,
                var_upper: &self.vars.1,
                dual_center: &self.dual_center,
                cone_shift: &[],
            }
        }
    }

    impl Random {
        /// A matrix with `per_row` entries in each row, at random columns.
        pub(crate) fn matrix(&mut self, rows: usize, cols: usize, per_row: usize) -> Csr<f64> {
            let entries: Vec<_> = (0..rows)
                .flat_map(|row| (0..per_row).map(move |_| row))
                .map(|row| (row, self.below(cols), self.symmetric()))
                .collect();
            Csr::from_triplets(rows, cols, entries).expect("valid entries")
        }
    }
}

#[cfg(test)]
mod tests {
    use super::testing::{Random, Vectors};
    use super::*;
    use crate::pdlp::scaling::power_iteration;

    /// One PDHG application `T` is a proximal-point step in the metric
    /// `M = [[I/τ, Aᵀ], [A, I/σ]]`, so when `τσ‖A‖² < 1` it is firmly
    /// nonexpansive there:
    /// `‖Tu − Tv‖² + ‖(I − T)u − (I − T)v‖² ≤ ‖u − v‖²`.
    ///
    /// Halpern anchoring and the reflection rely on this, and the
    /// fixed-point error that drives restarts is measured in the same
    /// metric. A sign error in either step, or a missing extrapolation,
    /// breaks it for some pair. The inequality holds for any `M`; the step
    /// condition only makes `M` positive definite, which this test does
    /// not probe.
    #[test]
    fn one_step_is_firmly_nonexpansive_in_the_pdhg_metric() {
        let (rows, cols) = (37, 29);
        let mut random = Random(0x0F1E_2D3C_4B5A_6978);
        let matrix = random.matrix(rows, cols, 3);
        let size = 0.9 / power_iteration(&matrix, 5000).unwrap();
        let weight = 1.7;
        let steps = Steps {
            primal: size / weight,
            dual: size * weight,
        };

        let metric_sq = |x: &[f64], y: &[f64]| {
            let mut ax = vec![0.0; rows];
            matrix.mul_vec(x, &mut ax);
            let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
            dot(x, x) / steps.primal + dot(y, y) / steps.dual + 2.0 * dot(y, &ax)
        };

        let mut engine = CpuEngine::<f64>::new(&matrix, 1).expect("one thread");
        // `T(z) − z`: after a recentering at `z`, the first Halpern step has
        // weight one half against an anchor at the origin, so its candidate
        // is the plain PDHG output.
        let mut movement = |vectors: &Vectors, x: &[f64], y: &[f64]| {
            engine.recenter(&vectors.around(&matrix, x, y).centered());
            block_on(engine.advance(steps, 1)).expect("the host answers");
            let (mut dx, mut dy) = (vec![0.0; cols], vec![0.0; rows]);
            engine.read_candidate(&mut dx, &mut dy);
            (dx, dy)
        };

        let less =
            |a: &[f64], b: &[f64]| -> Vec<f64> { a.iter().zip(b).map(|(a, b)| a - b).collect() };

        let plus =
            |a: &[f64], b: &[f64]| -> Vec<f64> { a.iter().zip(b).map(|(a, b)| a + b).collect() };

        for pair in 0..200 {
            let vectors = Vectors::random(&mut random, rows, cols);
            let ux: Vec<f64> = (0..cols).map(|_| 2.0 * random.symmetric()).collect();
            let uy: Vec<f64> = (0..rows).map(|_| 2.0 * random.symmetric()).collect();
            // Near and far pairs: projections switch between them either way.
            let spread = if pair % 2 == 0 { 2.0 } else { 1e-3 };
            let vx: Vec<f64> = ux.iter().map(|u| u + spread * random.symmetric()).collect();
            let vy: Vec<f64> = uy.iter().map(|u| u + spread * random.symmetric()).collect();
            let (mux, muy) = movement(&vectors, &ux, &uy);
            let (mvx, mvy) = movement(&vectors, &vx, &vy);

            let (dx, dy) = (less(&ux, &vx), less(&uy, &vy));
            let (ex, ey) = (less(&mux, &mvx), less(&muy, &mvy));
            let apart = metric_sq(&dx, &dy);
            let images = metric_sq(&plus(&dx, &ex), &plus(&dy, &ey));
            let residuals = metric_sq(&ex, &ey);
            assert!(apart > 0.0, "the metric must be positive definite");
            assert!(
                images + residuals <= apart * (1.0 + 1e-10),
                "pair {pair}: {images} + {residuals} > {apart}"
            );
        }
    }

    /// Splitting a pass changes the order of its sums and nothing else, so
    /// the candidate must be identical and the movement equal to rounding.
    #[cfg(feature = "threads")]
    #[test]
    fn threads_take_the_same_steps_as_one_thread() {
        let (rows, cols) = (53, 71);
        let mut random = Random(0x0123_4567_89AB_CDEF);
        let matrix = random.matrix(rows, cols, 4);
        let steps = Steps {
            primal: 0.11,
            dual: 0.07,
        };

        for threads in [2, 3, 8, 200] {
            let mut one = CpuEngine::<f64>::new(&matrix, 1).expect("one thread");
            let mut many = CpuEngine::<f64>::new(&matrix, threads).expect("a thread pool");
            let vectors = Vectors::random(&mut random, rows, cols);
            one.recenter(&vectors.centered());
            many.recenter(&vectors.centered());

            for iterations in [1, 1, 6, 100] {
                let expected = block_on(one.advance(steps, iterations)).expect("the host answers");
                let found = block_on(many.advance(steps, iterations)).expect("the host answers");

                for (found, expected) in [
                    (found.primal_sq, expected.primal_sq),
                    (found.dual_sq, expected.dual_sq),
                    (found.cross, expected.cross),
                ] {
                    assert!((found - expected).abs() <= 1e-12 * (1.0 + expected.abs()));
                }

                assert_eq!(many.candidate_x, one.candidate_x, "{threads} threads");
                assert_eq!(many.candidate_y, one.candidate_y, "{threads} threads");
            }
        }
    }

    #[cfg(feature = "threads")]
    #[test]
    fn reductions_reuse_storage_and_skip_unrecorded_steps() {
        let mut random = Random(53);
        let steps = Steps {
            primal: 0.11,
            dual: 0.07,
        };

        for (rows, cols) in [(0, 0), (0, 7), (9, 0), (17, 11)] {
            let matrix = random.matrix(rows, cols, cols.min(3));
            let mut engine = CpuEngine::<f32>::new(&matrix, 3).unwrap();
            let vectors = Vectors::random(&mut random, rows, cols);
            engine.recenter(&vectors.centered());
            let buffers = |engine: &CpuEngine<f32>, recorded: bool| {
                let Workers::Pool { primal, dual, .. } = &engine.workers else {
                    unreachable!()
                };
                assert_eq!(primal.is_empty(), !recorded || cols == 0);
                assert_eq!(dual.is_empty(), !recorded || rows == 0);
                (primal.as_ptr(), dual.as_ptr())
            };
            engine.batch::<false>(steps, 1, true);
            let first = buffers(&engine, true);
            engine.batch::<false>(steps, 5, false);
            assert_eq!(buffers(&engine, false), first);
            engine.batch::<false>(steps, 6, true);
            assert_eq!(buffers(&engine, true), first);
        }
    }
}
