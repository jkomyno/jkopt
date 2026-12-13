//! Native counterpart of the seven f32 solves in `examples/web/bench.html`.
//! Pass a device (`cpu`, `wgpu` or `cuda`) and a path to an MPS or QPS file.
//! Run a fresh process per model to include first-use compilation.

use std::time::Instant;

use jkopt::{Device, Precision, Settings, Solver, Status};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let device = match args.next().as_deref() {
        Some("cpu") => Device::Cpu,
        Some("wgpu") => Device::Wgpu,
        Some("cuda") => Device::Cuda,
        _ => return Err("expected cpu, wgpu or cuda followed by a model file".into()),
    };

    let text = std::fs::read_to_string(args.next().ok_or("missing model file")?)?;
    let start = Instant::now();
    let model = jkopt::parse_qps(&text)?;
    let settings = Settings {
        device,
        precision: Precision::F32,
        ..Settings::default()
    };
    let mut solver = Solver::new(&model.problem, settings)?;
    let ms = |t: Instant| t.elapsed().as_secs_f64() * 1e3;

    println!("model\tdevice\tprepare_ms");
    println!("{}\t{device}\t{:.6}", model.name, ms(start));
    println!("update\telapsed_ms\tstatus\titerations\tobjective\tworst");

    for i in 0..=6 {
        let costs = model
            .problem
            .objective()
            .iter()
            .enumerate()
            .map(|(j, c)| c * (1.0 + 0.01 * ((i * (j + 1)) as f64).sin()))
            .collect();

        let begin = Instant::now();

        if i > 0 {
            solver.set_objective(costs)?;
        }

        let result = solver.solve();
        let elapsed = ms(begin);
        let r = result.residuals;
        println!(
            "{i}\t{elapsed:.6}\t{:?}\t{}\t{:.9e}\t{:.3e}",
            result.status,
            result.iterations,
            result.objective,
            r.primal.max(r.dual).max(r.gap)
        );

        if result.status != Status::Optimal {
            return Err("unsolved update".into());
        }
    }
    Ok(())
}
