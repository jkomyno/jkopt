//! Solves LP files and checks each termination witness independently.
//!
//! Run `python3 scripts/run_infeas.py`, which decompresses the inputs from
//! `scripts/fetch_infeas.py` and runs this harness in parallel. To run it
//! directly: `cargo bench --bench infeas --features direct -- --method pdhg
//! --time-limit 30 FILE.mps...`. One TSV row per file goes to standard
//! output. `verified` is true when an infeasibility or unboundedness
//! certificate passes [`Certificate::verify`] on the parsed problem, or
//! when an optimal point has every relative residual within the tolerance.

use std::time::Duration;

use jkopt::{Settings, SettingsError, Solver, Status};

type Method = fn(&jkopt::Problem, Settings) -> Result<Solver, SettingsError>;

fn main() -> Result<(), String> {
    let mut method: Method = Solver::new;
    let mut settings = Settings::default();
    let mut files = Vec::new();
    let mut args = std::env::args().skip(1).filter(|arg| arg != "--bench");

    while let Some(arg) = args.next() {
        if !arg.starts_with("--") {
            files.push(arg);
            continue;
        }

        let value = args.next().ok_or_else(|| format!("{arg} needs a value"))?;
        let bad = |error: &dyn std::fmt::Display| format!("{arg} {value:?}: {error}");

        match arg.as_str() {
            "--method" => {
                method = match value.as_str() {
                    "pdhg" => Solver::new,
                    "auto" => Solver::new_auto,
                    "simplex" => Solver::new_simplex,
                    "hsd" => Solver::new_hsd,
                    _ => return Err(bad(&"expected pdhg, auto, simplex or hsd")),
                }
            }
            "--time-limit" => {
                let seconds: f64 = value.parse().map_err(|e| bad(&e))?;
                settings.time_limit =
                    Some(Duration::try_from_secs_f64(seconds).map_err(|e| bad(&e))?);
            }
            "--tolerance" => settings.tolerance = value.parse().map_err(|e| bad(&e))?,
            _ => return Err(format!("unknown option {arg}")),
        }
    }

    for path in &files {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
        let model = jkopt::parse_mps(&text).map_err(|e| format!("{path}: {e}"))?;
        let problem = &model.problem;
        let mut solver = method(problem, settings.clone()).map_err(|e| format!("{path}: {e}"))?;
        let solution = solver.solve();
        let r = solution.residuals;
        let verified = match (&solution.status, &solution.certificate) {
            (Status::Infeasible | Status::Unbounded, Some(proof)) => proof.verify(problem),
            (Status::Optimal, _) => r.primal.max(r.dual).max(r.gap) <= settings.tolerance,
            _ => false,
        };

        let name = std::path::Path::new(path)
            .file_name()
            .and_then(|name| name.to_str())
            .unwrap_or(path)
            .trim_end_matches(".mps");

        println!(
            "{name}\t{}\t{}\t{}\t{:?}\t{verified}\t{}\t{}\t{:.4}\t{:.2e}\t{:.2e}\t{:.2e}\t{:.10e}",
            problem.num_rows(),
            problem.num_vars(),
            problem.constraints().nnz(),
            solution.status,
            solution.iterations,
            solution.restarts,
            solution.solve_time.as_secs_f64(),
            r.primal,
            r.dual,
            r.gap,
            solution.objective,
        );
    }
    Ok(())
}
