//! Time complete forward and adjoint passes against planted optima.
//! Run with `--features wgpu -- wgpu` or `--features cuda -- cuda`.

use jkopt::{Csr, Device, Precision, QuadraticLayer, Settings};
use std::{error::Error, time::Instant};

const ROWS: usize = 256;
const COLS: usize = 3 * ROWS;

// D = R = I. Plant the exact primal and multiplier (x,y) by choosing
// c = Aᵀy - x and b = Ax + y. Plant the adjoint (w,v) by choosing
// v = -Aw, then upstream = Aᵀv - w.
fn run(device: Device, precision: Precision, batch: usize) -> Result<(), Box<dyn Error>> {
    let a = Csr::from_triplets(
        ROWS,
        COLS,
        (0..COLS).flat_map(|j| {
            [
                (j % ROWS, j, 1.),
                ((j * 7 + 5) % ROWS, j, -0.25),
                ((j + 17) % ROWS, j, 0.125),
            ]
        }),
    )?;
    let at = a.transpose();
    let signal = |len, rate: f64| {
        (0..len)
            .map(|i| (i as f64 * rate).sin())
            .collect::<Vec<_>>()
    };
    let x = signal(COLS * batch, 0.17);
    let y = signal(ROWS * batch, 0.23);
    let w = signal(COLS * batch, 0.31);
    let mut c = Vec::new();
    let mut b = Vec::new();
    let mut v = Vec::new();
    let mut upstream = Vec::new();

    for k in 0..batch {
        for i in 0..ROWS {
            b.push(a.row_dot(i, &x[k * COLS..]) + y[k * ROWS + i]);
            v.push(-a.row_dot(i, &w[k * COLS..]));
        }
        for j in 0..COLS {
            c.push(at.row_dot(j, &y[k * ROWS..]) - x[k * COLS + j]);
            upstream.push(at.row_dot(j, &v[k * ROWS..]) - w[k * COLS + j]);
        }
    }

    let mut layer = QuadraticLayer::new(
        a,
        vec![1.; COLS],
        vec![1.; ROWS],
        Settings {
            device,
            precision,
            tolerance: 1e-8,
            check_every: 16,
            iteration_limit: 128,
            ..Settings::default()
        },
    )?;

    let mut times = [0.; 7];
    let mut worst = 0f64;

    for round in 0..=times.len() {
        layer.reset();

        let begin = Instant::now();
        let output = layer.forward(&c, &b)?;
        let gradient = layer.backward(&output, &upstream)?;
        let ms = begin.elapsed().as_secs_f64() * 1000.;

        if round != 0 {
            times[round - 1] = ms;
        }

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
                worst = worst.max(diff);
            }
        }
    }
    times.sort_by(f64::total_cmp);
    let ms = times[times.len() / 2];
    println!(
        "{device}\t{precision}\t{batch}\t{ms:.4}\t{:.0}\t{worst:.3e}",
        1000. * batch as f64 / ms
    );
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let gpu = match std::env::args().nth(1).as_deref() {
        Some("wgpu") => Some(Device::Wgpu),
        Some("cuda") => Some(Device::Cuda),
        Some("--bench" | "cpu") | None => None,
        _ => return Err("expected cpu, wgpu or cuda".into()),
    };

    println!("device\tprecision\tbatch\tforward_backward_ms_p50\tsamples_per_s\tmax_abs_error");
    for batch in [1, 32, 256] {
        run(Device::Cpu, Precision::F64, batch)?;

        if let Some(device) = gpu {
            run(device, Precision::F32, batch)?;

            if device == Device::Cuda {
                run(device, Precision::F64, batch)?;
            }
        }
    }
    Ok(())
}
