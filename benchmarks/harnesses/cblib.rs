//! Solves one conic program written by scripts/compare_cblib.py.
//!
//! The input is whitespace-separated text: a line with the variable, row,
//! nonzero and cone counts; one `cost lower upper` line per variable; one
//! `lower upper` line per row; one `row column value` line per nonzero; and
//! one `first_row offset...` line per cone. Infinite bounds are `inf` and
//! `-inf`. The problem is a minimization.
//!
//! Prints one tab-separated result line. With `--point PATH` it also writes the
//! setup plus solve seconds, then `x`, then `y`, one value per line.

use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::time::{Duration, Instant};

use jkopt::{Bounds, Csr, Device, Precision, Problem, SecondOrderCone, Settings, Solver};

struct Options {
    input: PathBuf,
    point: Option<PathBuf>,
    settings: Settings,
}

fn options() -> Result<Options, String> {
    let mut input = None;
    let mut point = None;
    let mut settings = Settings::default();
    let mut args = std::env::args().skip(1).filter(|arg| arg != "--bench");

    while let Some(arg) = args.next() {
        if !arg.starts_with("--") {
            input = Some(PathBuf::from(arg));
            continue;
        }

        let value = args.next().ok_or_else(|| format!("{arg} needs a value"))?;
        let bad = |error: &dyn std::fmt::Display| format!("{arg} {value:?}: {error}");

        match arg.as_str() {
            "--point" => point = Some(PathBuf::from(value)),
            "--tolerance" => settings.tolerance = value.parse().map_err(|error| bad(&error))?,
            "--time-limit" => {
                let seconds: f64 = value.parse().map_err(|error| bad(&error))?;
                settings.time_limit =
                    Some(Duration::try_from_secs_f64(seconds).map_err(|error| bad(&error))?);
            }
            "--device" => {
                settings.device = match value.as_str() {
                    "cpu" => Device::Cpu,
                    "wgpu" => Device::Wgpu,
                    "cuda" => Device::Cuda,
                    _ => return Err(bad(&"expected cpu, wgpu or cuda")),
                };
            }
            "--precision" => {
                settings.precision = match value.as_str() {
                    "f32" => Precision::F32,
                    "f64" => Precision::F64,
                    _ => return Err(bad(&"expected f32 or f64")),
                };
            }
            _ => return Err(format!("unknown option {arg}")),
        }
    }

    Ok(Options {
        input: input.ok_or("missing input path")?,
        point,
        settings,
    })
}

fn read(text: &str) -> Result<Problem, String> {
    let mut lines = text.lines();
    let mut fields = |what: &str| {
        lines
            .next()
            .ok_or_else(|| format!("missing {what} line"))
            .map(str::split_whitespace)
    };

    let counts = fields("count")?
        .map(str::parse::<usize>)
        .collect::<Result<Vec<_>, _>>()
        .map_err(|error| format!("counts: {error}"))?;

    let &[vars, rows, nnz, cones] = counts.as_slice() else {
        return Err("expected four counts".into());
    };

    let number = |field: Option<&str>| -> Result<f64, String> {
        let field = field.ok_or("missing value")?;
        field.parse().map_err(|error| format!("{field:?}: {error}"))
    };

    let index = |field: Option<&str>| -> Result<usize, String> {
        let field = field.ok_or("missing index")?;
        field.parse().map_err(|error| format!("{field:?}: {error}"))
    };

    let mut cost = Vec::with_capacity(vars);
    let (mut var_lower, mut var_upper) = (Vec::with_capacity(vars), Vec::with_capacity(vars));

    for _ in 0..vars {
        let mut line = fields("variable")?;
        cost.push(number(line.next())?);
        var_lower.push(number(line.next())?);
        var_upper.push(number(line.next())?);
    }

    let (mut row_lower, mut row_upper) = (Vec::with_capacity(rows), Vec::with_capacity(rows));

    for _ in 0..rows {
        let mut line = fields("row")?;
        row_lower.push(number(line.next())?);
        row_upper.push(number(line.next())?);
    }

    let mut entries = Vec::with_capacity(nnz);

    for _ in 0..nnz {
        let mut line = fields("nonzero")?;
        entries.push((
            index(line.next())?,
            index(line.next())?,
            number(line.next())?,
        ));
    }

    let mut blocks = Vec::with_capacity(cones);

    for _ in 0..cones {
        let mut line = fields("cone")?;
        let first = index(line.next())?;
        let offset = line
            .map(|field| number(Some(field)))
            .collect::<Result<_, _>>()?;
        blocks.push(SecondOrderCone::new(first, offset).map_err(|error| error.to_string())?);
    }

    let matrix = Csr::from_triplets(rows, vars, entries).map_err(|error| error.to_string())?;
    let row_bounds = Bounds::new(row_lower, row_upper).map_err(|error| error.to_string())?;
    let var_bounds = Bounds::new(var_lower, var_upper).map_err(|error| error.to_string())?;

    Problem::minimize(cost, matrix, row_bounds, var_bounds)
        .and_then(|problem| problem.with_cones(blocks))
        .map_err(|error| error.to_string())
}

fn main() -> Result<(), String> {
    let options = options()?;
    let text = std::fs::read_to_string(&options.input)
        .map_err(|error| format!("{}: {error}", options.input.display()))?;
    let problem = read(&text)?;

    println!("status\titerations\tsetup_seconds\tseconds\tprimal\tdual\tgap\tobjective");
    let start = Instant::now();
    let solver = Solver::new(&problem, options.settings);
    let setup = start.elapsed().as_secs_f64();
    let solution = match solver {
        Ok(mut solver) => solver.solve(),
        Err(error) => {
            println!("SetupError: {error}\t\t{setup:.6}\t\t\t\t\t");
            return Ok(());
        }
    };

    let seconds = solution.solve_time.as_secs_f64();
    println!(
        "{:?}\t{}\t{setup:.6}\t{seconds:.6}\t{:.2e}\t{:.2e}\t{:.2e}\t{:.10e}",
        solution.status,
        solution.iterations,
        solution.residuals.primal,
        solution.residuals.dual,
        solution.residuals.gap,
        solution.objective,
    );

    if let Some(path) = &options.point {
        let write = || -> std::io::Result<()> {
            let mut out = BufWriter::new(std::fs::File::create(path)?);
            writeln!(out, "{}", setup + seconds)?;

            for value in solution.x.iter().chain(&solution.y) {
                writeln!(out, "{value:e}")?;
            }

            out.flush()
        };
        write().map_err(|error| format!("{}: {error}", path.display()))?;
    }
    Ok(())
}
