//! Read the complete MPS fixtures from scripts/check_small_lp.py in batches.
//! Each model gets a fresh solver. Only the process is reused.

use jkopt::{Settings, Solver, parse_qps};
use std::io::{self, BufRead};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut text = String::new();

    for line in io::stdin().lock().lines() {
        let line = line?;
        text.push_str(&line);
        text.push('\n');

        if line == "ENDATA" {
            let model = parse_qps(&text)?;
            let settings = Settings {
                tolerance: 1e-8,
                iteration_limit: 4096,
                ..Settings::default()
            };
            let result = Solver::new_simplex(&model.problem, settings)?.solve();
            println!("{:?}\t{:.16e}", result.status, result.objective);
            text.clear();
        }
    }

    if !text.is_empty() {
        return Err("truncated MPS fixture".into());
    }
    Ok(())
}
