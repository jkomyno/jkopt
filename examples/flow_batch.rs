//! Alternate CPU and GPU solves of independent fixed-charge paths.
//! Run scripts/generate_lots.py, then build this example with wgpu or cuda.

use jkopt::{Bounds, Csr, Device, MilpStatus, Problem, Settings, parse_mps, solve_milp};
use std::time::Duration;

type Error = Box<dyn std::error::Error>;

fn main() -> Result<(), Error> {
    let gpu = match std::env::args().nth(1).as_deref() {
        Some("cuda") => Device::Cuda,
        Some("wgpu") | None => Device::Wgpu,
        _ => return Err("expected wgpu or cuda".into()),
    };

    println!("horizon\tpaths\ttrial\tdevice\tobjective\tsolve_us");
    for (horizon, count) in [(128, 1), (128, 32), (8, 512)] {
        let path = format!(".cache/benchmarks/lots/lots-{horizon}.mps");
        let model = parse_mps(&std::fs::read_to_string(path)?)?;
        let p = &model.problem;
        let rows = p.num_rows();
        let cols = p.num_vars();
        let mut entries = Vec::new();
        let mut integers = Vec::new();

        for copy in 0..count {
            for i in 0..rows {
                let (indices, values) = p.constraints().row(i);

                for (&j, &v) in indices.iter().zip(values) {
                    entries.push((copy * rows + i, copy * cols + j as usize, v));
                }
            }

            integers.extend(model.integer_columns.iter().map(|j| copy * cols + j));
        }

        let repeat = |b: &Bounds| Bounds::new(b.lower().repeat(count), b.upper().repeat(count));
        let mut batch = Problem::minimize(
            p.objective().repeat(count),
            Csr::from_triplets(count * rows, count * cols, entries)?,
            repeat(p.row_bounds())?,
            repeat(p.var_bounds())?,
        )?;

        for trial in 0..=6 {
            let mut costs = p.objective().repeat(count);

            for (j, c) in costs.iter_mut().enumerate() {
                *c += ((trial * (j + 1) + j / cols) % 7) as f64;
            }
            batch.set_objective(costs)?;

            let mut order = [Device::Cpu, gpu];

            if trial % 2 == 1 {
                order.reverse();
            }

            let mut reference = None;

            for device in order {
                let settings = Settings {
                    device,
                    time_limit: Some(Duration::from_secs(5)),
                    ..Settings::default()
                };
                let r = solve_milp(&batch, &integers, settings, 1)?;
                assert_eq!(r.status, MilpStatus::Optimal);
                let point = r.incumbent.unwrap();
                assert_eq!(point.violation, 0.);
                if let Some(previous) = reference.replace(point.objective) {
                    assert_eq!(point.objective, previous);
                }
                println!(
                    "{horizon}\t{count}\t{trial}\t{device}\t{}\t{:.3}",
                    point.objective,
                    r.solve_time.as_secs_f64() * 1e6
                );
            }
        }
    }
    Ok(())
}
