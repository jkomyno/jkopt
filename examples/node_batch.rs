//! Compare serial node relaxations with a packed sparse LP on Metal.
//! Run with `mise exec -- cargo run --release --features wgpu --example node_batch`.

use jkopt::{Bounds, Csr, Device, Precision, Problem, Settings, Solver, Status, relaxation_batch};
use std::time::{Duration, Instant};

type Error = Box<dyn std::error::Error>;

const BLOCKS: usize = 8;

// Each block maximizes 2x + 3y with x+y <= 4, x+3y <= 6, x <= u.
// For u >= 0 the optimum is x = min(3,u), y = (6-x)/3.
fn parent() -> Result<Problem, Error> {
    let n = 2 * BLOCKS;
    let a = Csr::from_triplets(
        n,
        n,
        (0..BLOCKS).flat_map(|b| {
            let i = 2 * b;
            [
                (i, i, 1.),
                (i, i + 1, 1.),
                (i + 1, i, 1.),
                (i + 1, i + 1, 3.),
            ]
        }),
    )?;
    Ok(Problem::maximize(
        [2., 3.].repeat(BLOCKS),
        a,
        Bounds::at_most([4., 6.].repeat(BLOCKS))?,
        Bounds::nonnegative(n),
    )?)
}

fn boxes(k: usize, trial: usize) -> Result<Vec<Bounds>, jkopt::ProblemError> {
    (0..k)
        .map(|l| {
            let mut hi = vec![4.; 2 * BLOCKS];

            for b in 0..BLOCKS {
                let i = (l * 7 + trial * 11 + b * 5) % k;
                hi[2 * b] = 4. * i as f64 / (k - 1) as f64;
            }

            Bounds::new(vec![0.; 2 * BLOCKS], hi)
        })
        .collect()
}

fn run(
    solver: &mut Solver,
    p: &Problem,
    nodes: &[Bounds],
    packed: bool,
) -> Result<(f64, f64), Error> {
    let start = Instant::now();
    let mut points = Vec::new();

    if packed {
        let batch = relaxation_batch(p, nodes)?;
        solver.set_var_bounds(batch.var_bounds().clone())?;
        points.push(solver.solve());
    } else {
        for node in nodes {
            solver.set_var_bounds(node.clone())?;
            points.push(solver.solve());
        }
    }

    let elapsed = start.elapsed().as_secs_f64() * 1e3;
    let mut error = 0f64;

    for (l, node) in nodes.iter().enumerate() {
        let (result, offset, stride) = if packed {
            (&points[0], l, nodes.len())
        } else {
            (&points[l], 0, 1)
        };

        if result.status != Status::Optimal {
            return Err(format!("lane {l} returned {:?}", result.status).into());
        }

        for b in 0..BLOCKS {
            let x = node.upper()[2 * b].min(3.);

            for (j, expected) in [x, (6. - x) / 3.].into_iter().enumerate() {
                let actual = result.x[offset + stride * (2 * b + j)];

                if !actual.is_finite() {
                    return Err("nonfinite coordinate".into());
                }
                error = error.max((actual - expected).abs());
            }
        }
    }

    if error > 1e-3 {
        return Err(format!("maximum error {error}").into());
    }

    Ok((elapsed, error))
}

fn main() -> Result<(), Error> {
    let p = parent()?;
    let cpu = Settings {
        tolerance: 1e-6,
        time_limit: Some(Duration::from_secs(5)),
        ..Settings::default()
    };
    let gpu = Settings {
        device: Device::Wgpu,
        precision: Precision::F32,
        ..cpu.clone()
    };

    println!("lanes\ttrial\tmethod\twall_ms\tmax_error");
    for k in [17, 129] {
        let initial = relaxation_batch(&p, &boxes(k, 0)?)?;
        let mut sessions = [
            ("simplex", Solver::new_simplex(&p, cpu.clone())?),
            ("wgpu", Solver::new(&p, gpu.clone())?),
            ("packed_wgpu", Solver::new(&initial, gpu.clone())?),
        ];

        for trial in 0..=5 {
            let nodes = boxes(k, trial)?;

            for (label, solver) in &mut sessions {
                let (ms, err) = run(solver, &p, &nodes, *label == "packed_wgpu")?;

                if trial > 0 {
                    println!("{k}\t{trial}\t{label}\t{ms:.6}\t{err:.8e}");
                }
            }
            sessions.rotate_left(1);
        }
    }
    Ok(())
}
