//! Measure synchronized CSR products with the same split and gather as PDHG.

use super::*;
use crate::pdlp::{block_on, precision};
use std::time::Instant;

fn sample<T: GpuReal, M: GpuReal>(client: &Client, matrix: &Csr<f64>, repeats: usize) -> String {
    if !GpuEngine::<T, M>::supported(client) {
        return "unsupported\tNA\tNA\tNA".to_owned();
    }

    let rounded = matrix.cast::<M>();
    let a = DeviceCsr::<T, M>::upload(client, &rounded);
    let x: Vec<_> = (0..matrix.ncols())
        .map(|j| <T as Real>::from_f64(((j % 257) as f64 - 128.) / 128.))
        .collect();
    let input = Buffer::upload(client, &x);
    let output = Buffer::<T>::reserve(client, matrix.nrows());
    let (count, dim) = grid(client, matrix.nrows());
    let launch = || {
        let p = a.times(client, &input);
        row_products::launch::<T, M>(
            client,
            count.clone(),
            dim,
            p.ptr.arg(),
            p.idx.arg(),
            p.val.arg(),
            p.vector.arg(),
            output.arg(),
            p.summed,
        );
    };
    launch();

    block_on(client.sync()).unwrap();

    let start = Instant::now();

    for _ in 0..repeats {
        launch();
    }

    block_on(client.sync()).unwrap();

    let nanos = start.elapsed().as_nanos();
    let [values] = block_on(read(client, [&output])).unwrap();
    let reference = rounded.cast::<f64>();
    let x: Vec<_> = x.into_iter().map(Real::to_f64).collect();
    let mut error = 0_f64;

    for (i, &v) in values.iter().enumerate() {
        let expected = reference.compensated_row_dot(i, &x);
        let norm: f64 = reference.row(i).1.iter().map(|a| a.abs()).sum();
        let difference = (v - expected).abs() / (1. + norm);
        assert!(difference.is_finite());
        error = error.max(difference);
    }

    assert!(
        error
            <= if T::PRECISION == Precision::F32 {
                1e-5
            } else {
                1e-12
            }
    );
    let bytes = a.val.len * size_of::<M>();

    format!("ok\t{bytes}\t{nanos}\t{error}")
}

#[test]
#[ignore = "requires local inputs and a CubeCL runtime"]
fn products() {
    use precision::{device, input, variable};

    let device = device();
    let client = match device {
        Device::Cpu => cubecl::Device::cpu()
            .expect("requires --features wgpu,cubecl/cpu")
            .client(),
        _ => block_on(client(device)).unwrap(),
    };

    let repeats = variable("REPEATS", "64").parse().unwrap();
    let trials: usize = variable("TRIALS", "5").parse().unwrap();
    assert!(trials > 0 && repeats > 0);
    println!("spmv\tname\tdevice\ttrial\tside\tmode\tnnz\trepeats\tstatus\tvalue_bytes\tns\terror");

    for name in variable(
        "INPUTS",
        "afiro,sc50a,sc50b,assignment-64,assignment-256,assignment-708",
    )
    .split(',')
    {
        let p = input(name);
        let (_, scaled) =
            crate::pdlp::Scaling::new(p.constraints(), p.row_bounds(), p.objective(), p.cones());
        let transpose = scaled.transpose();
        let mut order = [Precision::F64, Precision::Mixed, Precision::F32];

        for trial in 1..=trials {
            for (side, matrix) in [("A", &scaled), ("At", &transpose)] {
                let nnz = matrix.nnz();

                for mode in order {
                    let result = match mode {
                        Precision::F32 => sample::<f32, f32>(&client, matrix, repeats),
                        Precision::F64 => sample::<f64, f64>(&client, matrix, repeats),
                        Precision::Mixed => sample::<f64, f32>(&client, matrix, repeats),
                    };

                    println!(
                        "spmv\t{name}\t{device}\t{trial}\t{side}\t{mode}\t{nnz}\t{repeats}\t{result}"
                    );
                }
            }

            order.rotate_left(1);
        }
    }
}
