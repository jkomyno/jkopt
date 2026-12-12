//! Device prototype of the matrix-free Newton product (A W Aᵀ + R) p.
//! Keep this test-only until the rest of conjugate gradients can stay on device.

use super::*;
use crate::pdlp::engine::{block_on, testing::Random};

// Fuse each diagonal operation with its sparse gather. The intermediate
// W Aᵀ p stays on device, including when a long row needs segment sums.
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
        temp[j] = weights[j] * row_product::<F>(ptr, idx, val, direction, j, summed);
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
        output[i] = row_product::<F>(ptr, idx, val, temp, i, summed) + diagonal[i] * direction[i];
    }
}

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
