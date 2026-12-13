//! Compare cold simplex with crossover from automatic LP selection and PDHG.
//! Each input is an MPS file. Integer restrictions are deliberately relaxed.

use jkopt::{BasisStatus, Settings, Solver, parse_mps};
use std::time::{Duration, Instant};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!(
        "name\ttrial\tmode\tseed_status\tseed_iterations\tpushes\tstructural\tstatus\titerations\tobjective\tprimal\tdual\tgap\twall_ms"
    );
    for file in std::env::args().skip(1) {
        let model = parse_mps(&std::fs::read_to_string(file)?)?;
        let p = &model.problem;
        let mut modes = ["cold", "auto", "pdhg"];

        for trial in 1..=3 {
            for mode in modes {
                let start = Instant::now();
                let settings = Settings {
                    time_limit: Some(Duration::from_secs(1)),
                    tolerance: 1e-8,
                    ..Settings::default()
                };
                let (mut s, seed, pushes) = if mode == "cold" {
                    (Solver::new_simplex(p, settings)?, None, 0)
                } else {
                    let opts = Settings {
                        time_limit: Some(Duration::from_millis(200)),
                        tolerance: 1e-6,
                        ..Settings::default()
                    };
                    let mut s = if mode == "auto" {
                        Solver::new_auto(p, opts)?
                    } else {
                        Solver::new(p, opts)?
                    };
                    let seed = s.solve();
                    let pushes = s.crossover(settings)?;
                    (s, Some(seed), pushes)
                };

                let count = s
                    .basis()
                    .unwrap()
                    .0
                    .iter()
                    .filter(|&&b| b == BasisStatus::Basic)
                    .count();

                let r = s.solve();
                let elapsed = start.elapsed();
                let (status, it) = seed
                    .map(|p| (format!("{:?}", p.status), p.iterations))
                    .unwrap_or(("-".into(), 0));

                println!(
                    "{}\t{trial}\t{mode}\t{status}\t{it}\t{pushes}\t{count}\t{:?}\t{}\t{:.12e}\t{:.4e}\t{:.4e}\t{:.4e}\t{:.3}",
                    model.name,
                    r.status,
                    r.iterations,
                    r.objective,
                    r.residuals.primal,
                    r.residuals.dual,
                    r.residuals.gap,
                    elapsed.as_secs_f64() * 1e3
                );
            }
            modes.rotate_left(1);
        }
    }
    Ok(())
}
