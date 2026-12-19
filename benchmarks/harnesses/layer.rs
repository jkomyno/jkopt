//! Time complete forward and adjoint passes against planted optima.
//! Run with `--features wgpu -- wgpu` or `--features cuda -- cuda`.

use jkopt::{Csr, Device, Precision, QuadraticLayer, Settings};
use std::{error::Error, time::Instant};

// D = R = I. Plant the exact primal and multiplier (x,y) by choosing
// c = Aᵀy - x and b = Ax + y. Plant the adjoint (w,v) by choosing
// v = -Aw, then upstream = Aᵀv - w.
fn run(gpu: Option<Device>, rows: usize, batch: usize, paired: bool) -> Result<(), Box<dyn Error>> {
    let cols = 3 * rows;
    let a = Csr::from_triplets(
        rows,
        cols,
        (0..cols).flat_map(|j| {
            [
                (j % rows, j, 1.),
                ((j * 7 + 5) % rows, j, -0.25),
                ((j + 17) % rows, j, 0.125),
            ]
        }),
    )?;
    let at = a.transpose();
    let mut methods = vec![(Device::Cpu, Precision::F64)];

    if let Some(device) = gpu {
        methods.push((device, Precision::F32));

        if device == Device::Cuda {
            methods.push((device, Precision::F64));
        }
    }

    let mut layers = Vec::new();

    for (device, precision) in methods {
        let layer = QuadraticLayer::new(
            a.clone(),
            vec![1.; cols],
            vec![1.; rows],
            Settings {
                device,
                precision,
                tolerance: 1e-8,
                check_every: 16,
                iteration_limit: 128,
                ..Settings::default()
            },
        )?;

        layers.push((device, precision, layer, [0.; 7], 0.0_f64));
    }

    for round in 0..=7 {
        let phase = if paired { round as f64 * 0.13 } else { 0. };
        let signal = |len, rate: f64| {
            (0..len)
                .map(|i| (i as f64 * rate + phase).sin())
                .collect::<Vec<_>>()
        };
        let x = signal(cols * batch, 0.17);
        let y = signal(rows * batch, 0.23);
        let w = signal(cols * batch, 0.31);
        let mut c = Vec::new();
        let mut b = Vec::new();
        let mut v = Vec::new();
        let mut upstream = Vec::new();

        for k in 0..batch {
            for i in 0..rows {
                b.push(a.row_dot(i, &x[k * cols..]) + y[k * rows + i]);
                v.push(-a.row_dot(i, &w[k * cols..]));
            }
            for j in 0..cols {
                c.push(at.row_dot(j, &y[k * rows..]) - x[k * cols + j]);
                upstream.push(at.row_dot(j, &v[k * rows..]) - w[k * cols + j]);
            }
        }

        for step in 0..layers.len() {
            let index = (round + step) % layers.len();
            let (device, precision, layer, times, worst) = &mut layers[index];
            layer.reset();

            let begin = Instant::now();
            let output = layer.forward(&c, &b)?;
            let gradient = layer.backward(&output, &upstream)?;
            let ms = begin.elapsed().as_secs_f64() * 1000.;

            let mut error = 0.0_f64;

            for (found, expected) in [
                (output.primal(), &x),
                (output.dual(), &y),
                (&gradient.costs, &w),
                (&gradient.targets, &v),
            ] {
                assert_eq!(found.len(), expected.len());
                for (a, b) in found.iter().zip(expected) {
                    let diff = (a - b).abs();
                    assert!(diff < 1e-6, "incorrect result {a} vs {b}");
                    error = error.max(diff);
                }
            }

            if paired {
                println!("{rows}\t{batch}\t{round}\t{device}\t{precision}\t{ms:.6}\t{error:.12e}");
            }

            if round != 0 {
                times[round - 1] = ms;
                *worst = worst.max(error);
            }
        }
    }

    if !paired {
        for (device, precision, _, mut times, worst) in layers {
            times.sort_by(f64::total_cmp);
            let ms = times[times.len() / 2];
            println!(
                "{device}\t{precision}\t{batch}\t{ms:.4}\t{:.0}\t{worst:.3e}",
                1000. * batch as f64 / ms
            );
        }
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let gpu = match std::env::args().nth(1).as_deref() {
        Some("wgpu") => Some(Device::Wgpu),
        Some("cuda") => Some(Device::Cuda),
        Some("--bench" | "cpu") | None => None,
        _ => return Err("expected cpu, wgpu or cuda".into()),
    };

    if std::env::args().any(|arg| arg == "--paired") {
        println!("rows\tbatch\tround\tdevice\tprecision\tms\tmax_abs_error");
        for (rows, batch) in [(256, 1), (256, 33), (256, 256), (65536, 1), (131072, 1)] {
            run(gpu, rows, batch, true)?;
        }
    } else {
        println!("device\tprecision\tbatch\tforward_backward_ms_p50\tsamples_per_s\tmax_abs_error");
        for batch in [1, 32, 256] {
            run(gpu, 256, batch, false)?;
        }
    }
    Ok(())
}
