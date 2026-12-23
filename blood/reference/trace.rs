//! Dump every projected primal point, including steps between KKT checks.
use jkopt::{Settings, Solver};
use std::io::{BufWriter, Write};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let path = args.next().ok_or("expected file")?;
    let model = jkopt::parse_qps(&std::fs::read_to_string(path)?)?;
    let settings = Settings {
        tolerance: 1e-6,
        iteration_limit: args.next().ok_or("expected iteration limit")?.parse()?,
        ..Settings::default()
    };
    let mut solver = Solver::new(&model.problem, settings)?;
    let mut out = BufWriter::new(std::io::stdout().lock());
    let mut point = Vec::with_capacity((model.problem.num_vars() + 1) * 8);
    let mut error = None;
    solver.solve_with_hook(|step, x| {
        point.clear();
        point.extend_from_slice(&step.to_le_bytes());
        for v in x {
            point.extend_from_slice(&v.to_le_bytes());
        }
        error = out.write_all(&point).err();
        error.is_none()
    })?;
    if let Some(err) = error {
        return Err(err.into());
    }
    out.flush()?;
    Ok(())
}
