//! Batched preconditioned CG. The sparse operator stays on the device
//! across forward and backward calls. The batch index varies fastest.

use super::*;
use crate::pdlp::{LayerError, engine::block_on, pcg};

// Single samples retain the segmented CSR path. In a batch, neighboring
// invocations gather the same sparse row for consecutive samples.
#[cube]
fn gather<F: Float>(
    ptr: &[u32],
    idx: &[u32],
    val: &[F],
    x: &[F],
    pos: usize,
    batch: usize,
    #[comptime] summed: bool,
) -> F {
    if batch == 1 {
        row_product::<F>(ptr, idx, val, x, pos, summed)
    } else {
        let i = pos / batch;
        let lane = pos % batch;
        let mut acc = F::new(0.0_f32);
        for k in ptr[i] as usize..ptr[i + 1] as usize {
            acc += val[k] * x[idx[k] as usize * batch + lane];
        }
        acc
    }
}

#[cube(launch)]
fn weighted<F: Float>(
    ptr: &[u32],
    idx: &[u32],
    val: &[F],
    direction: &[F],
    weights: &[F],
    temp: &mut [F],
    #[comptime] summed: bool,
) {
    let j = ABSOLUTE_POS;
    if j < temp.len() {
        let batch = temp.len() / weights.len();
        temp[j] = weights[j / batch] * gather::<F>(ptr, idx, val, direction, j, batch, summed);
    }
}

#[cube(launch)]
fn shifted<F: Float>(
    ptr: &[u32],
    idx: &[u32],
    val: &[F],
    temp: &[F],
    diagonal: &[F],
    direction: &[F],
    output: &mut [F],
    #[comptime] summed: bool,
) {
    let i = ABSOLUTE_POS;
    if i < output.len() {
        let batch = output.len() / diagonal.len();
        output[i] =
            gather::<F>(ptr, idx, val, temp, i, batch, summed) + diagonal[i / batch] * direction[i];
    }
}

#[cube(launch)]
fn precondition<F: Float>(r: &[F], inverse: &[F], z: &mut [F], terms: &mut [F]) {
    let i = ABSOLUTE_POS;
    if i < r.len() {
        let batch = r.len() / inverse.len();
        let v = r[i] * inverse[i / batch];
        z[i] = v;
        terms[i] = v * r[i];
    }
}

#[cube(launch)]
fn products<F: Float>(p: &[F], q: &[F], terms: &mut [F]) {
    let i = ABSOLUTE_POS;
    if i < p.len() {
        terms[i] = p[i] * q[i];
    }
}

// Each right-hand side has its own step length and stopping condition.
// The host normalizes each initial preconditioned residual to one or zero.
#[cube(launch)]
fn advance<F: Float + LaunchArg>(
    rho: &[F],
    dot: &[F],
    p: &[F],
    q: &[F],
    delta: &mut [F],
    r: &mut [F],
    threshold: F,
) {
    let i = ABSOLUTE_POS;
    if i < r.len() {
        let k = i % rho.len();
        if rho[k] > threshold && dot[k] > F::new(0.0_f32) {
            let alpha = rho[k] / dot[k];
            delta[i] += alpha * p[i];
            r[i] -= alpha * q[i];
        }
    }
}

#[cube(launch)]
fn search<F: Float + LaunchArg>(rho: &[F], next: &[F], z: &[F], p: &mut [F], threshold: F) {
    let i = ABSOLUTE_POS;
    if i < p.len() {
        let k = i % rho.len();
        if next[k] > threshold && rho[k] > threshold {
            p[i] = z[i] + (next[k] / rho[k]) * p[i];
        } else {
            p[i] = F::new(0.0_f32);
        }
    }
}

impl<T: GpuReal> DeviceCsr<T> {
    fn batched<'a>(
        &'a self,
        client: &Client,
        vector: &'a Buffer<T>,
        batch: usize,
    ) -> Product<'a, T> {
        if batch == 1 {
            return self.times(client, vector);
        }

        Product {
            ptr: &self.ptr,
            idx: &self.idx,
            val: &self.val,
            vector,
            summed: false,
        }
    }
}

pub(in crate::pdlp) trait Iteration: Send {
    fn correct(
        &mut self,
        residual: &[f64],
        delta: &mut [f64],
        tol: f64,
        steps: usize,
    ) -> Result<(), LayerError>;
}

pub(in crate::pdlp) fn prepare(
    op: &pcg::Operator<'_>,
    device: Device,
    precision: Precision,
) -> Result<Box<dyn Iteration>, LayerError> {
    let client = block_on(super::client(device)).map_err(LayerError::Settings)?;

    if !client.properties().supports_type(match precision {
        Precision::F32 => f32::cube_type(),
        Precision::F64 => f64::cube_type(),
    }) {
        return Err(LayerError::Settings(SettingsError::PrecisionUnsupported {
            device,
            precision,
        }));
    }
    match precision {
        Precision::F32 => Ok(Box::new(Cg::<f32>::new(client, op)?)),
        Precision::F64 => Ok(Box::new(Cg::<f64>::new(client, op)?)),
    }
}

struct Cg<T> {
    client: Client,
    a: DeviceCsr<T>,
    at: DeviceCsr<T>,
    weights: Buffer<T>,
    diagonal: Buffer<T>,
    inverse: Buffer<T>,
    scale: Vec<f64>,
    work: Option<Work<T>>,
}

struct Work<T> {
    temp: Buffer<T>,
    product: Buffer<T>,
    direction: Buffer<T>,
    terms: Buffer<T>,
    rho: SumTree<T>,
    next: SumTree<T>,
    dot: SumTree<T>,
}

impl<T: GpuReal> Cg<T> {
    fn new(client: Client, op: &pcg::Operator<'_>) -> Result<Self, LayerError> {
        let representable = |&v: &f64| {
            let t = Real::to_f64(T::from_f64(v));
            t.is_finite() && (v == 0. || t != 0.)
        };

        if !op
            .a
            .values()
            .iter()
            .chain(op.weights)
            .chain(op.diagonal)
            .chain(op.inverse)
            .all(representable)
        {
            return Err(LayerError::InvalidData);
        }

        let upload = |v: &[f64]| {
            Buffer::<T>::upload(
                &client,
                &v.iter().copied().map(Real::from_f64).collect::<Vec<_>>(),
            )
        };
        Ok(Self {
            a: DeviceCsr::upload(&client, &op.a.cast()),
            at: DeviceCsr::upload(&client, &op.transpose.cast()),
            weights: upload(op.weights),
            diagonal: upload(op.diagonal),
            inverse: upload(op.inverse),
            scale: op.inverse.iter().map(|v| v.sqrt()).collect(),
            work: None,
            client,
        })
    }
}

impl<T: GpuReal> Iteration for Cg<T> {
    fn correct(
        &mut self,
        residual: &[f64],
        delta: &mut [f64],
        tol: f64,
        steps: usize,
    ) -> Result<(), LayerError> {
        let client = &self.client;
        let m = self.diagonal.len;
        let n = self.weights.len;
        let batch = residual.len() / m;
        let size = residual.len();

        if batch
            .checked_mul(n.max(m))
            .is_none_or(|v| v > u32::MAX as usize)
        {
            return Err(LayerError::Shape);
        }

        if self.work.as_ref().is_some_and(|w| w.direction.len != size) {
            self.work = None;
        }

        let w = self.work.get_or_insert_with(|| Work {
            temp: Buffer::reserve(client, n * batch),
            product: Buffer::reserve(client, size),
            direction: Buffer::reserve(client, size),
            terms: Buffer::reserve(client, size),
            rho: SumTree::new(client, m, batch),
            next: SumTree::new(client, m, batch),
            dot: SumTree::new(client, m, batch),
        });

        let mut scales = Vec::with_capacity(batch);

        let mut packed = vec![T::default(); size];

        for (k, rhs) in residual.chunks_exact(m).enumerate() {
            let norm = rhs
                .iter()
                .zip(&self.scale)
                .map(|(r, s)| (r * s).powi(2))
                .sum::<f64>()
                .sqrt();

            // Fall back to scaled sums for extreme exponents.
            let norm = if norm == 0. || !norm.is_finite() {
                rhs.iter()
                    .zip(&self.scale)
                    .fold(0f64, |v, (r, s)| v.hypot(r * s))
            } else {
                norm
            };

            if !norm.is_finite() {
                return Err(LayerError::Numerical);
            }
            scales.push(norm);

            if norm != 0. {
                for (i, &v) in rhs.iter().enumerate() {
                    packed[i * batch + k] = T::from_f64(v / norm);
                }
            }
        }

        let r = Buffer::upload(client, &packed);
        let solution = Buffer::<T>::zeros(client, size);
        let (count, dim) = grid(client, size);
        let (cols, cdim) = grid(client, n * batch);
        let tol = if T::PRECISION == Precision::F32 {
            tol.max(1e-5)
        } else {
            tol
        };

        let threshold = T::from_f64(tol * tol);

        precondition::launch::<T>(
            client,
            count.clone(),
            dim,
            r.arg(),
            self.inverse.arg(),
            w.direction.arg(),
            w.terms.arg(),
        );
        w.rho.launch(client, &w.terms, false);

        for _ in 0..steps {
            let t = self.at.batched(client, &w.direction, batch);
            weighted::launch::<T>(
                client,
                cols.clone(),
                cdim,
                t.ptr.arg(),
                t.idx.arg(),
                t.val.arg(),
                t.vector.arg(),
                self.weights.arg(),
                w.temp.arg(),
                t.summed,
            );
            let a = self.a.batched(client, &w.temp, batch);
            shifted::launch::<T>(
                client,
                count.clone(),
                dim,
                a.ptr.arg(),
                a.idx.arg(),
                a.val.arg(),
                a.vector.arg(),
                self.diagonal.arg(),
                w.direction.arg(),
                w.product.arg(),
                a.summed,
            );
            products::launch::<T>(
                client,
                count.clone(),
                dim,
                w.direction.arg(),
                w.product.arg(),
                w.terms.arg(),
            );
            w.dot.launch(client, &w.terms, false);
            advance::launch::<T>(
                client,
                count.clone(),
                dim,
                w.rho.sums().arg(),
                w.dot.sums().arg(),
                w.direction.arg(),
                w.product.arg(),
                solution.arg(),
                r.arg(),
                threshold,
            );
            precondition::launch::<T>(
                client,
                count.clone(),
                dim,
                r.arg(),
                self.inverse.arg(),
                w.product.arg(),
                w.terms.arg(),
            );
            w.next.launch(client, &w.terms, false);
            search::launch::<T>(
                client,
                count.clone(),
                dim,
                w.rho.sums().arg(),
                w.next.sums().arg(),
                w.product.arg(),
                w.direction.arg(),
                threshold,
            );
            std::mem::swap(&mut w.rho, &mut w.next);
        }

        let [out] = block_on(read(client, [&solution])).map_err(|_| LayerError::Device)?;

        for (k, dy) in delta.chunks_exact_mut(m).enumerate() {
            for (i, v) in dy.iter_mut().enumerate() {
                *v = out[i * batch + k] * scales[k];
            }
        }
        Ok(())
    }
}

#[cfg(test)]
use crate::pdlp::engine::testing::Random;

#[cfg(test)]
fn check<T: GpuReal>(client: &Client, tolerance: f64) {
    let mut rng = Random(0x5187);

    for (m, n, degree) in [(512, 1536, 12), (5, 2048, 512), (2048, 5, 3)] {
        let matrix = rng.matrix(m, n, degree);
        let at = matrix.transpose();
        let a_gpu = DeviceCsr::<T>::upload(client, &matrix.cast());
        let at_gpu = DeviceCsr::<T>::upload(client, &at.cast());
        let p: Vec<_> = (0..m).map(|i| ((i % 17) as f64 - 8.) / 8.).collect();
        let w: Vec<_> = (0..n).map(|j| ((j % 7) + 1) as f64 / 8.).collect();
        let r: Vec<_> = (0..m).map(|i| ((i % 5) + 1) as f64 / 4.).collect();
        let upload = |v: &[f64]| {
            Buffer::<T>::upload(
                client,
                &v.iter().copied().map(Real::from_f64).collect::<Vec<_>>(),
            )
        };
        let direction = upload(&p);
        let weights = upload(&w);
        let diagonal = upload(&r);
        let temp = Buffer::<T>::reserve(client, n);
        let output = Buffer::<T>::reserve(client, m);
        let t = at_gpu.times(client, &direction);
        let (count, dim) = grid(client, n);
        weighted::launch::<T>(
            client,
            count,
            dim,
            t.ptr.arg(),
            t.idx.arg(),
            t.val.arg(),
            t.vector.arg(),
            weights.arg(),
            temp.arg(),
            t.summed,
        );
        let a = a_gpu.times(client, &temp);
        let (count, dim) = grid(client, m);
        shifted::launch::<T>(
            client,
            count,
            dim,
            a.ptr.arg(),
            a.idx.arg(),
            a.val.arg(),
            a.vector.arg(),
            diagonal.arg(),
            direction.arg(),
            output.arg(),
            a.summed,
        );
        let [found] = block_on(read(client, [&output])).expect("read Newton product");
        let intermediate: Vec<_> = (0..n).map(|j| w[j] * at.row_dot(j, &p)).collect();

        for i in 0..m {
            let expected = matrix.row_dot(i, &intermediate) + r[i] * p[i];
            assert!(
                (found[i] - expected).abs() <= tolerance * (1. + expected.abs()),
                "{m}x{n} row {i} device {} vs CPU {expected}",
                found[i]
            );
        }
    }
}

#[cfg(feature = "wgpu")]
#[test]
fn normal_product_wgpu() {
    let client = cubecl::Device::wgpu(cubecl::wgpu::WgpuDeviceKind::DefaultDevice)
        .expect("a wgpu device")
        .client();
    check::<f32>(&client, 1e-4);
}

#[cfg(feature = "cuda")]
#[test]
#[ignore = "requires an NVIDIA device with double precision"]
fn normal_product_cuda() {
    let client = cubecl::Device::cuda(0).expect("a CUDA device").client();
    check::<f64>(&client, 1e-11);
}
