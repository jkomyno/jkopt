//! Solve a .cone model or replay a peer's prices on the original f64 data.
//! See benchmarks/socp-certificates.md for the comparison protocol.

#[path = "../benchmarks/harnesses/cone_input.rs"]
mod cone_input;

use std::time::{Duration, Instant};
use std::{env, error::Error, fs, io};

use jkopt::{Certificate, Precision, Settings, SocpCertificate, Solver, Status};

fn main() -> Result<(), Box<dyn Error>> {
    let path = env::args().nth(1).ok_or("expected a .cone input")?;
    let problem = cone_input::read(&fs::read_to_string(path)?)?;
    let input = io::read_to_string(io::stdin())?;
    let mut fields = input.split_whitespace();
    let mode = fields.next().ok_or("expected solve, point or ray")?;
    let tolerance: f64 = fields.next().ok_or("missing gap tolerance")?.parse()?;
    let mut solve_ns = 0;
    let (status, x, y) = if mode == "solve" {
        let settings = Settings {
            tolerance: fields.next().ok_or("missing solver tolerance")?.parse()?,
            time_limit: Some(Duration::try_from_secs_f64(
                fields.next().ok_or("missing time limit")?.parse()?,
            )?),
            precision: Precision::F64,
            ..Settings::default()
        };

        let start = Instant::now();
        let solution = Solver::new(&problem, settings)?.solve();
        solve_ns = start.elapsed().as_nanos();
        let prices = match solution.certificate {
            Some(Certificate::Infeasible { y }) => y,
            _ => solution.y,
        };

        (solution.status, solution.x, prices)
    } else {
        let mut values: Vec<f64> = fields.map(str::parse).collect::<Result<_, _>>()?;

        match mode {
            "point" if values.len() == problem.num_vars() + problem.num_rows() => {
                let prices = values.split_off(problem.num_vars());
                (Status::Optimal, values, prices)
            }
            "ray" if values.len() == problem.num_rows() => (Status::Infeasible, Vec::new(), values),
            _ => return Err("invalid peer record".into()),
        }
    };

    let start = Instant::now();
    let mut bounds = None;
    let verified = match status {
        Status::Optimal => {
            bounds = SocpCertificate::recover(&problem, &x, &y, tolerance)
                .and_then(|proof| proof.verify(&problem, tolerance));
            bounds.is_some()
        }
        Status::Infeasible => {
            Certificate::recover_conic_ray(&problem, &y).is_some_and(|proof| proof.verify(&problem))
        }
        _ => false,
    };

    let check_ns = start.elapsed().as_nanos();
    let interval = bounds.map_or_else(|| "null".to_owned(), |(lo, hi)| format!("[{lo},{hi}]"));
    println!(
        r#"{{"status":"{status:?}","solve_ns":{solve_ns},"check_ns":{check_ns},"verified":{verified},"bounds":{interval}}}"#
    );
    Ok(())
}
