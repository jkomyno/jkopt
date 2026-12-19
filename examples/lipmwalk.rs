//! Measure the cost of a fresh solve and a warm update on each LIPMWALK step.
//! Fetch the models with `uv run scripts/fetch_convex.py --suite mpc`, then run
//! `mise exec -- cargo run --locked --release --features direct --example lipmwalk`.
//! Append `-- --auto` to benchmark automatic selection.

use std::time::{Duration, Instant};

use jkopt::{Problem, Settings, Solver, Status};

type Error = Box<dyn std::error::Error>;

fn fresh(problem: &Problem, auto: bool) -> Result<Solver, Error> {
    let settings = Settings {
        time_limit: Some(Duration::from_secs(1)),
        ..Settings::default()
    };

    let build = if auto {
        Solver::new_auto
    } else {
        Solver::new_direct
    };
    Ok(build(problem, settings)?)
}

fn main() -> Result<(), Error> {
    let auto = std::env::args().skip(1).any(|arg| arg == "--auto");
    let mut steps = Vec::new();

    for i in 0..=6 {
        let path = format!(".cache/benchmarks/convex/lipmwalk{i}.qps");
        let model = jkopt::parse_qps(&std::fs::read_to_string(path)?)?;

        steps.push(model.problem);
    }

    println!("trial\tstep\tmode\tsetup_ms\ttotal_ms\tstatus\titerations\tobjective\tworst");

    for trial in 0..6 {
        let mut session = fresh(&steps[0], auto)?;

        if session.solve().status != Status::Optimal {
            return Err("initial LIPMWALK solve failed".into());
        }

        for (step, problem) in steps.iter().enumerate().skip(1) {
            for warm in [trial % 2 == 0, trial % 2 != 0] {
                let mode = if warm { "warm" } else { "cold" };
                let mut cold;
                let start = Instant::now();
                let solver = if warm {
                    session.set_objective(problem.objective().to_vec())?;
                    session.set_row_bounds(problem.row_bounds().clone())?;
                    &mut session
                } else {
                    cold = fresh(problem, auto)?;
                    &mut cold
                };

                let setup = start.elapsed().as_secs_f64() * 1e3;
                let result = solver.solve();
                let total = start.elapsed().as_secs_f64() * 1e3;
                let r = result.residuals;

                println!(
                    "{trial}\t{step}\t{mode}\t{setup:.6}\t{total:.6}\t{:?}\t{}\t{:.10e}\t{:.6e}",
                    result.status,
                    result.iterations,
                    result.objective,
                    r.primal.max(r.dual).max(r.gap)
                );

                if solver.problem() != problem {
                    return Err("LIPMWALK changed more than costs and row bounds".into());
                }

                if result.status != Status::Optimal {
                    return Err("unsolved LIPMWALK step".into());
                }
            }
        }
    }

    Ok(())
}
