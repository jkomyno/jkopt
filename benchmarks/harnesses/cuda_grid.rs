//! Compare one and two NVIDIA GPUs on the same LP, alternating run order.

use std::time::{Duration, Instant};

use jkopt::{Device, Precision, Settings, Solver, Status, parse_mps};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args_os()
        .skip(1)
        .find(|arg| arg != "--bench")
        .ok_or("expected an MPS file")?;

    let lp = parse_mps(&std::fs::read_to_string(path)?)?.problem;
    eprintln!(
        "{} rows, {} columns, {} nonzeros",
        lp.num_rows(),
        lp.num_vars(),
        lp.constraints().nnz()
    );
    let devices = [Device::Cuda, Device::CudaGrid { rows: 1, cols: 2 }];
    let mut objective = None::<f64>;
    let mut times = [[0.0; 5]; 2];

    println!("trial\tdevice\tsetup_s\tsolve_s\titerations\tobjective\tprimal\tdual\tgap");
    for trial in 0..=5 {
        for index in [trial % 2, 1 - trial % 2] {
            let device = devices[index];
            let settings = Settings {
                device,
                precision: Precision::F64,
                tolerance: 1e-4,
                time_limit: Some(Duration::from_secs(45)),
                check_every: 512,
                ..Settings::default()
            };

            let start = Instant::now();
            let mut solver = Solver::new(&lp, settings)?;
            let setup = start.elapsed().as_secs_f64();
            let result = solver.solve();
            let seconds = result.solve_time.as_secs_f64();
            let residual = result.residuals;
            println!(
                "{trial}\t{device}\t{setup:.6}\t{seconds:.6}\t{}\t{:.10e}\t{:.6e}\t{:.6e}\t{:.6e}",
                result.iterations, result.objective, residual.primal, residual.dual, residual.gap
            );
            assert_eq!(result.status, Status::Optimal);
            let reference = objective.get_or_insert(result.objective);
            assert!((result.objective - *reference).abs() <= 1e-4 * (1.0 + reference.abs()));

            if trial > 0 {
                times[index][trial - 1] = seconds;
            }
        }
    }

    let [one, two] = times.map(|mut samples| {
        samples.sort_by(f64::total_cmp);
        samples[2]
    });

    eprintln!(
        "Median solve after warmup: {one:.3} s on one GPU, {two:.3} s on two ({:.2}x)",
        one / two
    );
    Ok(())
}
