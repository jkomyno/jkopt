//! A differentiable batch of diagonal quadratic programs sharing a sparse matrix.

use super::{Device, Instant, Precision, Settings, SettingsError, pcg, validate_settings};
use crate::Csr;
use std::{collections::BTreeMap, fmt, sync::Arc};

/// A failed layer setup, forward pass or vector-Jacobian product.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum LayerError {
    /// The device or settings cannot run this layer.
    Settings(SettingsError),
    /// A dimension is empty or an input has the wrong length.
    Shape,
    /// A value is nonfinite or a diagonal is outside its domain.
    InvalidData,
    /// The rows with zero compliance could not be certified independent.
    Rank,
    /// The output belongs to a different layer.
    ForeignOutput,
    /// The batch exhausted its iteration budget.
    IterationLimit,
    /// The batch exhausted its wall-clock budget.
    TimeLimit,
    /// The caller cancelled the solve through [`Settings::control`].
    Interrupted,
    /// The iteration broke down or stopped improving before verification.
    Numerical,
    /// The device could not return a result.
    Device,
}

impl fmt::Display for LayerError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Settings(e) => return e.fmt(f),
            Self::Shape => "invalid quadratic layer or batch dimensions",
            Self::InvalidData => "invalid value in quadratic layer data",
            Self::Rank => "could not certify independence of hard equality rows",
            Self::ForeignOutput => "forward result belongs to another layer",
            Self::IterationLimit => "quadratic layer iteration limit reached",
            Self::TimeLimit => "quadratic layer time limit reached",
            Self::Interrupted => "quadratic layer solve interrupted",
            Self::Numerical => "quadratic layer failed numerical verification",
            Self::Device => "quadratic layer device failure",
        })
    }
}

impl std::error::Error for LayerError {}

// Sparse elimination only for hard rows. Positive compliance already
// supplies an independent slack column. Limit fill for optional rank checks.
fn check_rank(a: &Csr<f64>, compliance: &[f64]) -> Result<(), LayerError> {
    if compliance.iter().all(|&r| r > 0.) {
        return Ok(());
    }

    let mut basis = vec![None::<BTreeMap<u32, f64>>; a.ncols()];
    let mut stored = 0;

    for (i, &r) in compliance.iter().enumerate() {
        if r > 0. {
            continue;
        }

        let (cols, vals) = a.row(i);
        let scale = vals.iter().fold(0f64, |s, v| s.max(v.abs()));
        let mut row: BTreeMap<_, _> = cols
            .iter()
            .copied()
            .zip(vals.iter().map(|v| v / scale))
            .collect();

        loop {
            let (&j, &v) = row.first_key_value().ok_or(LayerError::Rank)?;

            if !v.is_finite() {
                return Err(LayerError::Rank);
            }
            if v == 0. {
                row.remove(&j);
                continue;
            }

            if let Some(pivot) = &basis[j as usize] {
                row.remove(&j);

                for (&k, &value) in pivot {
                    *row.entry(k).or_default() -= v * value;
                }
            } else {
                if v.abs() <= 1e-12 {
                    return Err(LayerError::Rank);
                }

                row.remove(&j);
                stored += row.len();

                if stored > 2 * 1024 * 1024 {
                    return Err(LayerError::Rank);
                }

                for x in row.values_mut() {
                    *x /= v;
                }
                basis[j as usize] = Some(row);
                break;
            }
        }
    }
    Ok(())
}

/// Solutions in contiguous sample-major order. Keep this output for
/// [backpropagation](QuadraticLayer::backward), even across later passes.
#[derive(Debug, Clone)]
pub struct LayerOutput {
    id: Arc<()>,
    x: Vec<f64>,
    y: Vec<f64>,
    iterations: u64,
}

impl LayerOutput {
    /// The minimizers, with one row of length `A.ncols()` per sample.
    #[must_use]
    pub fn primal(&self) -> &[f64] {
        &self.x
    }

    /// Multipliers in the convention `D x + c = Aᵀ y`.
    #[must_use]
    pub fn dual(&self) -> &[f64] {
        &self.y
    }

    /// Iteration rounds including refinement. GPU counts scheduled
    /// rounds, including masked steps before the next host check.
    #[must_use]
    pub fn iterations(&self) -> u64 {
        self.iterations
    }
}

/// Vector-Jacobian product of the batch minimizers. Shared gradients
/// are summed over the batch. No averaging or loss scaling is applied.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct LayerGradients {
    /// Derivatives with respect to sample-major linear costs.
    pub costs: Vec<f64>,
    /// Derivatives with respect to sample-major row targets.
    pub targets: Vec<f64>,
    /// Derivatives for stored coefficients in the order of [`Csr::values`].
    pub values: Vec<f64>,
    /// Derivatives for the shared positive objective diagonal.
    pub curvature: Vec<f64>,
    /// Derivatives for the shared row compliance, one-sided at zero.
    pub compliance: Vec<f64>,
}

enum Backend {
    Cpu(pcg::Workspace),
    #[cfg(all(any(feature = "wgpu", feature = "cuda"), not(target_family = "wasm")))]
    Gpu(Box<dyn super::gpu::normal::Iteration>),
}

/// Batched, implicitly differentiable quadratic optimization.
///
/// Each sample minimizes `½ xᵀ D x + cᵀ x` plus a term
/// `(A_i x − b_i)² / (2 R_i)` for each row with positive compliance.
/// Zero compliance imposes the hard equality `A_i x = b_i`. Variables
/// are free. The matrix, diagonal curvature D and compliance R are shared.
///
/// # Examples
///
/// Project two predictions onto the line where the coordinates sum to one.
///
/// ```
/// use jkopt::{Csr, QuadraticLayer, Settings};
/// let a = Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)])?;
/// let mut layer = QuadraticLayer::new(a, vec![1., 1.], vec![0.], Settings::default())?;
/// let out = layer.forward(&[-2., 0., 0., -1.], &[1., 1.])?;
/// assert_eq!(out.primal(), &[1.5, -0.5, 0., 1.]);
/// let grad = layer.backward(&out, &[1., 0., 0., 1.])?;
/// assert_eq!(grad.targets, [0.5, 0.5]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct QuadraticLayer {
    id: Arc<()>,
    a: Csr<f64>,
    at: Csr<f64>,
    weights: Vec<f64>,
    compliance: Vec<f64>,
    inverse: Vec<f64>,
    settings: Settings,
    warm: Vec<f64>,
    backend: Backend,
}

impl QuadraticLayer {
    /// Prepare a shared sparse operator and its Jacobi preconditioner.
    ///
    /// # Errors
    ///
    /// Requires a nonempty matrix, finite positive curvature per column,
    /// finite nonnegative compliance per row and independent hard rows.
    /// The conservative sparse rank check rejects small pivots or excessive
    /// fill. CPU execution uses one thread and double precision. Native
    /// wgpu and CUDA builds can use a single device in a supported
    /// precision. Device and precision errors never switch to CPU.
    pub fn new(
        a: Csr<f64>,
        curvature: Vec<f64>,
        compliance: Vec<f64>,
        settings: Settings,
    ) -> Result<Self, LayerError> {
        let (m, n) = (a.nrows(), a.ncols());

        validate_settings(&settings).map_err(LayerError::Settings)?;

        if !settings.tolerance.is_finite() {
            return Err(LayerError::InvalidData);
        }

        if m == 0 || n == 0 || curvature.len() != n || compliance.len() != m {
            return Err(LayerError::Shape);
        }

        if curvature
            .iter()
            .any(|v| !v.is_finite() || *v <= 0. || !v.recip().is_finite())
            || compliance.iter().any(|v| !v.is_finite() || *v < 0.)
        {
            return Err(LayerError::InvalidData);
        }
        check_rank(&a, &compliance)?;

        let weights: Vec<_> = curvature.into_iter().map(f64::recip).collect();
        let mut inverse = Vec::with_capacity(m);

        for (i, &r) in compliance.iter().enumerate() {
            let (cols, vals) = a.row(i);
            let d = cols
                .iter()
                .zip(vals)
                .fold(r, |d, (&j, &v)| d + v * v * weights[j as usize]);

            if !d.is_finite() || !d.recip().is_finite() {
                return Err(LayerError::Numerical);
            }
            inverse.push(1. / d);
        }

        let at = a.transpose();
        let backend = match settings.device {
            Device::Cpu if settings.threads == 1 && settings.precision == Precision::F64 => {
                Backend::Cpu(pcg::Workspace::new(m, n))
            }
            #[cfg(all(any(feature = "wgpu", feature = "cuda"), not(target_family = "wasm")))]
            Device::Wgpu | Device::Cuda => {
                let op = pcg::Operator {
                    a: &a,
                    transpose: &at,
                    weights: &weights,
                    inverse: &inverse,
                    diagonal: &compliance,
                };
                Backend::Gpu(super::gpu::normal::prepare(
                    &op,
                    settings.device,
                    settings.precision,
                )?)
            }
            _ => return Err(LayerError::Settings(SettingsError::UnsupportedLayer)),
        };
        Ok(Self {
            id: Arc::new(()),
            a,
            at,
            weights,
            compliance,
            inverse,
            settings,
            warm: Vec::new(),
            backend,
        })
    }

    /// Forget all per-sample dual warm starts.
    pub fn reset(&mut self) {
        self.warm.clear();
    }

    /// Solve a nonempty batch with costs of shape `[batch, columns]`
    /// and targets of shape `[batch, rows]`, flattened in row-major order.
    /// An unchanged batch size reuses the last successful dual by slot.
    ///
    /// # Errors
    ///
    /// Rejects malformed or nonfinite inputs. A limit, breakdown or failed
    /// verification returns an error for the batch without updating warm starts.
    pub fn forward(&mut self, costs: &[f64], targets: &[f64]) -> Result<LayerOutput, LayerError> {
        let y = if self.warm.len() == targets.len() {
            self.warm.clone()
        } else {
            vec![0.; targets.len()]
        };

        let result = self.solve(costs, targets, y)?;
        self.warm.clone_from(&result.y);
        Ok(result)
    }

    // A dual upstream is nonzero in higher-order VJPs. Adjoint solves must
    // neither depend on nor replace the next forward pass's warm start.
    pub(crate) fn adjoint(
        &mut self,
        primal: &[f64],
        dual: &[f64],
    ) -> Result<LayerOutput, LayerError> {
        // The stopping test has an absolute part, which a small upstream would
        // pass with no iterations. Solve each sample near unit size instead.
        // Powers of two scale exactly.
        let (m, n) = (self.a.nrows(), self.a.ncols());
        let scales: Vec<_> = primal
            .chunks(n)
            .zip(dual.chunks(m))
            .map(|(g, h)| {
                let size = g.iter().chain(h).fold(0f64, |size, v| size.max(v.abs()));

                if size > 0. {
                    size.log2().floor().exp2()
                } else {
                    1.
                }
            })
            .collect();

        let scaled = |values: &[f64], width| -> Vec<f64> {
            values
                .iter()
                .enumerate()
                .map(|(i, v)| v / scales.get(i / width).copied().unwrap_or(1.))
                .collect()
        };
        let (primal, dual) = (scaled(primal, n), scaled(dual, m));
        let mut output = self.solve(&primal, &dual, vec![0.; dual.len()])?;

        for (values, width) in [(&mut output.x, n), (&mut output.y, m)] {
            for (values, scale) in values.chunks_exact_mut(width).zip(&scales) {
                for v in values {
                    *v *= scale;

                    if !v.is_finite() {
                        return Err(LayerError::Numerical);
                    }
                }
            }
        }

        Ok(output)
    }

    /// Backpropagate a scalar loss through a saved forward pass. Supply
    /// `d loss / d x` in the same layout as [`LayerOutput::primal`].
    /// This solves the adjoint equations independently of the forward trace.
    ///
    /// # Errors
    ///
    /// Rejects foreign outputs and invalid upstream gradients. The adjoint
    /// has the same limits and verification requirements as [`Self::forward`].
    pub fn backward(
        &mut self,
        output: &LayerOutput,
        upstream: &[f64],
    ) -> Result<LayerGradients, LayerError> {
        if !Arc::ptr_eq(&self.id, &output.id) {
            return Err(LayerError::ForeignOutput);
        }

        if upstream.len() != output.x.len() {
            return Err(LayerError::Shape);
        }

        let zeros = vec![0.; output.y.len()];
        let adj = self.adjoint(upstream, &zeros)?;
        let (m, n) = (self.a.nrows(), self.a.ncols());
        let mut curvature = vec![0.; n];

        let mut compliance = vec![0.; m];

        let mut values = vec![0.; self.a.nnz()];

        // For adjoint (w,v), D w + g = Aᵀ v, A w + R v = 0.
        // Hence dc = w, db = v and dA = -y wᵀ - v xᵀ.
        for k in 0..output.x.len() / n {
            let (x, w) = (&output.x[k * n..], &adj.x[k * n..]);
            let (y, v) = (&output.y[k * m..], &adj.y[k * m..]);

            for j in 0..n {
                curvature[j] += w[j] * x[j];
            }

            for i in 0..m {
                compliance[i] -= v[i] * y[i];
                let start = self.a.row_ptr()[i] as usize;

                for (pos, &j) in self.a.row(i).0.iter().enumerate() {
                    values[start + pos] -= y[i] * w[j as usize] + v[i] * x[j as usize];
                }
            }
        }

        if values
            .iter()
            .chain(&curvature)
            .chain(&compliance)
            .any(|v| !v.is_finite())
        {
            return Err(LayerError::Numerical);
        }

        Ok(LayerGradients {
            costs: adj.x,
            targets: adj.y,
            curvature,
            compliance,
            values,
        })
    }

    fn solve(
        &mut self,
        costs: &[f64],
        targets: &[f64],
        mut y: Vec<f64>,
    ) -> Result<LayerOutput, LayerError> {
        let start = Instant::now();
        let (m, n) = (self.a.nrows(), self.a.ncols());
        let batch = costs.len() / n;

        if batch == 0
            || !costs.len().is_multiple_of(n)
            || batch.checked_mul(m) != Some(targets.len())
        {
            return Err(LayerError::Shape);
        }

        if costs.iter().chain(targets).any(|v| !v.is_finite()) {
            return Err(LayerError::InvalidData);
        }
        let mut x = vec![0.; costs.len()];

        let mut residual = vec![0.; y.len()];

        let mut delta = vec![0.; y.len()];
        let mut iterations = 0;
        let mut best = f64::INFINITY;
        let mut stalls = 0;
        #[cfg(all(any(feature = "wgpu", feature = "cuda"), not(target_family = "wasm")))]
        let mut device_steps = 8usize;

        loop {
            // Reconstruct and check each sample in f64, including after
            // a warm start. Mask completed lanes before the next correction.
            let mut worst = 0f64;

            for k in 0..batch {
                let c = &costs[k * n..][..n];
                let b = &targets[k * m..][..m];
                let x = &mut x[k * n..][..n];
                let y = &y[k * m..][..m];
                let residual = &mut residual[k * m..][..m];

                self.at.mul_vec(y, x);

                for j in 0..n {
                    x[j] = (x[j] - c[j]) * self.weights[j];

                    if !x[j].is_finite() {
                        return Err(LayerError::Numerical);
                    }
                }

                let mut error = 0f64;

                for i in 0..m {
                    residual[i] = b[i] - self.compliance[i] * y[i] - self.a.row_dot(i, x);

                    if !residual[i].is_finite() {
                        return Err(LayerError::Numerical);
                    }
                    error = error.max(residual[i].abs() / (1. + b[i].abs()));
                }
                if error <= self.settings.tolerance {
                    residual.fill(0.);
                }
                worst = worst.max(error);
            }
            if worst <= self.settings.tolerance {
                return Ok(LayerOutput {
                    id: self.id.clone(),
                    x,
                    y,
                    iterations,
                });
            }
            if iterations >= self.settings.iteration_limit {
                return Err(LayerError::IterationLimit);
            }

            if self.settings.expired(start) {
                return Err(if self.settings.interrupted() {
                    LayerError::Interrupted
                } else {
                    LayerError::TimeLimit
                });
            }

            if worst < best * 0.99 {
                best = worst;
                stalls = 0;
            } else {
                stalls += 1;

                if stalls >= 8 {
                    return Err(LayerError::Numerical);
                }
            }

            let steps = (self.settings.iteration_limit - iterations)
                .min(self.settings.check_every as u64)
                .min(256) as usize;

            let tolerance = (self.settings.tolerance * 0.1).clamp(1e-14, 1e-2);
            let used = match &mut self.backend {
                Backend::Cpu(work) => {
                    let op = pcg::Operator {
                        a: &self.a,
                        transpose: &self.at,
                        weights: &self.weights,
                        inverse: &self.inverse,
                        diagonal: &self.compliance,
                    };

                    let mut used = 0;

                    for (rhs, dy) in residual.chunks_exact(m).zip(delta.chunks_exact_mut(m)) {
                        work.residual.copy_from_slice(rhs);
                        let (count, _) = work
                            .solve(&op, dy, tolerance, steps)
                            .ok_or(LayerError::Numerical)?;
                        used = used.max(count);
                    }
                    used
                }
                #[cfg(all(any(feature = "wgpu", feature = "cuda"), not(target_family = "wasm")))]
                Backend::Gpu(device) => {
                    // A short first block avoids dispatching an entire
                    // check interval for well-conditioned systems. Grow
                    // the Krylov space if refinement needs more passes.
                    let scheduled = steps.min(m).min(device_steps);

                    if iterations > 0 {
                        device_steps = (device_steps * 2).min(256);
                    }

                    device.correct(&residual, &mut delta, tolerance, scheduled)?;
                    scheduled
                }
            };

            if used == 0 {
                return Err(LayerError::Numerical);
            }
            iterations += used as u64;

            for (v, &d) in y.iter_mut().zip(&delta) {
                *v += d;
            }
        }
    }
}
