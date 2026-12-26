//! The executable entry point; reusable behavior lives in the library.

use std::process::ExitCode;
use std::time::Duration;

use jkopt::{Device, MilpError, MilpStatus, Precision, Settings, Solver, Status};

const USAGE: &str = "\
Usage: jkopt solve <FILE.mps|FILE.qps> [OPTIONS]

Options:
  --method <auto|pdhg|hsd|direct|simplex|milp>  Solver method [default: pdhg]
  --relax                   Explicitly ignore integer restrictions and indicator rows
  --search-stats            Report MILP bounds, search timings and times to gap targets
  --node-limit <N>          MILP relaxation limit [default: 10000]
  --solution <FILE>         Write named primal values to a new TSV file
  --device <cpu|wgpu|cuda>  Where the iteration runs [default: cpu]
  --grid <ROWSxCOLS>        Split the matrix across CPU tiles or CUDA devices
  --threads <N>             CPU threads of the iteration [default: 1]
  --precision <f32|f64>     Working precision of the iteration [default: f64]
  --tolerance <REL>         Relative optimality tolerance [default: 1e-4]
  --iteration-limit <N>     Stop after N iterations
  --time-limit <SECONDS>    Stop after this much wall-clock time
  --check-every <N>         Iterations between convergence checks [default: 64]

Exit status: 0 if optimal, 1 if the solve stopped for any other reason, 2 on bad input.";

fn main() -> ExitCode {
    match run(std::env::args().skip(1)) {
        Ok(true) => ExitCode::SUCCESS,
        Ok(_) => ExitCode::from(1),
        Err(message) => {
            eprintln!("jkopt: {message}");
            ExitCode::from(2)
        }
    }
}

fn run(mut args: impl Iterator<Item = String>) -> Result<bool, String> {
    match args.next().as_deref() {
        Some("solve") => {}
        Some("--help" | "-h") | None => {
            println!("{USAGE}");
            return Ok(true);
        }
        Some(other) => return Err(format!("unknown command {other:?}\n\n{USAGE}")),
    }

    let mut path = None;
    let mut method = String::from("pdhg");
    let mut relax = false;
    let mut search_stats = false;
    let mut node_limit = None;
    let mut output = None;
    let mut grid = None;
    let mut settings = Settings::default();

    while let Some(arg) = args.next() {
        let mut value = || {
            args.next()
                .ok_or_else(|| format!("{arg} needs a value\n\n{USAGE}"))
        };

        match arg.as_str() {
            "--method" => method = value()?,
            "--search-stats" => search_stats = true,
            "--relax" => relax = true,
            "--node-limit" => node_limit = Some(parse(&arg, &value()?)?),
            "--solution" => output = Some(value()?),
            "--device" => {
                settings.device = match value()?.as_str() {
                    "cpu" => Device::Cpu,
                    "wgpu" => Device::Wgpu,
                    "cuda" => Device::Cuda,
                    other => return Err(format!("unknown device {other:?}")),
                }
            }
            "--precision" => {
                settings.precision = match value()?.as_str() {
                    "f32" => Precision::F32,
                    "f64" => Precision::F64,
                    other => return Err(format!("unknown precision {other:?}")),
                }
            }
            "--grid" => {
                let shape = value()?;
                let (rows, cols) = shape.split_once('x').ok_or("--grid expects ROWSxCOLS")?;
                grid = Some((parse(&arg, rows)?, parse(&arg, cols)?));
            }
            "--threads" => settings.threads = parse(&arg, &value()?)?,
            "--tolerance" => settings.tolerance = parse(&arg, &value()?)?,
            "--iteration-limit" => settings.iteration_limit = parse(&arg, &value()?)?,
            "--time-limit" => {
                let seconds: f64 = parse(&arg, &value()?)?;
                settings.time_limit = Some(
                    Duration::try_from_secs_f64(seconds)
                        .map_err(|error| format!("--time-limit: {error}"))?,
                );
            }
            "--check-every" => settings.check_every = parse(&arg, &value()?)?,
            flag if flag.starts_with('-') => {
                return Err(format!("unknown option {flag}\n\n{USAGE}"));
            }
            _ if path.is_none() => path = Some(arg),
            _ => return Err(format!("unexpected argument {arg:?}\n\n{USAGE}")),
        }
    }

    if let Some((rows, cols)) = grid {
        settings.device = match settings.device {
            Device::Cpu => Device::CpuGrid { rows, cols },
            Device::Cuda => Device::CudaGrid { rows, cols },
            _ => return Err("--grid requires --device cpu or cuda".to_owned()),
        };
    }

    let path = path.ok_or_else(|| format!("missing input file\n\n{USAGE}"))?;
    let text = std::fs::read_to_string(&path).map_err(|error| format!("{path}: {error}"))?;
    let model = jkopt::parse_qps(&text).map_err(|error| format!("{path}: {error}"))?;
    let problem = &model.problem;
    println!(
        "problem     {} ({} rows, {} columns, {} nonzeros)",
        model.name,
        problem.num_rows(),
        problem.num_vars(),
        problem.constraints().nnz()
    );
    let write_point = |x: &[f64]| -> Result<(), String> {
        if let Some(path) = &output {
            save_point(path, &model.column_names, x).map_err(|e| format!("{path}: {e}"))?;
        }
        Ok(())
    };

    if method == "milp" {
        if relax {
            return Err("--relax conflicts with --method milp".into());
        }

        let observer = search_stats.then(jkopt::Control::new);
        settings.control = observer.clone();
        let result = model
            .solve_milp(settings, node_limit.unwrap_or(10000))
            .map_err(|error| match error {
                MilpError::UnboundedIndicator(row) => format!(
                    "unsupported indicator row {:?}: its activity is unbounded",
                    model.row_names[row]
                ),
                error => error.to_string(),
            })?;

        println!("status      {:?}", result.status);
        println!("method      {:?}", result.method);
        println!("integers    {}", model.integer_columns.len());
        if let Some(elapsed) = result.first_incumbent_time {
            println!("first_incumbent_s {:.9}", elapsed.as_secs_f64());
        }

        if let Some(point) = result.incumbent {
            println!("objective   {:.16e}", point.objective);
            println!("violation   {:.16e}", point.violation);
            write_point(&point.x)?;
        }

        if let Some(bound) = result.best_bound {
            println!("best bound  {bound:.16e}");
        }

        if let Some(gap) = result.gap {
            println!("gap         {gap:.16e}");
        }

        if let Some(observer) = observer {
            let work = observer.progress();

            for (target, time) in ["10", "1", "0_1", "0_01"].into_iter().zip(work.gap_times) {
                if let Some(time) = time {
                    println!("gap_{target}pct_s {:.9}", time.as_secs_f64());
                }
            }

            if let Some(value) = work.root_bound {
                println!("root_bound {value:.16e}");
            }

            if let Some(value) = work.strengthened_bound {
                println!("strengthened_bound {value:.16e}");
            }

            println!("tree_lps {}", work.tree_lps);
            println!("tree_lp_s {:.9}", work.tree_lp_time.as_secs_f64());
            println!("mir_rounds {}", work.mir_rounds);
            println!("mir_s {:.9}", work.mir_time.as_secs_f64());
        }

        println!("nodes       {}", result.nodes);
        println!("iterations  {}", result.iterations);
        println!("time        {:.9} s", result.solve_time.as_secs_f64());

        return Ok(result.status == MilpStatus::Optimal);
    }

    if search_stats {
        return Err("--search-stats requires --method milp".into());
    }

    if node_limit.is_some() {
        return Err("--node-limit requires --method milp".into());
    }

    if !model.integer_columns.is_empty() {
        if !relax {
            return Err("integer columns require --method milp or --relax".into());
        }

        println!(
            "note        {} integer columns relaxed to continuous",
            model.integer_columns.len()
        );
    }

    let (device, precision) = (settings.device, settings.precision);
    let mut solver = match method.as_str() {
        "pdhg" => Solver::new(problem, settings),
        "direct" => Solver::new_direct(problem, settings),
        "simplex" => Solver::new_simplex(problem, settings),
        "auto" => Solver::new_auto(problem, settings),
        "hsd" => Solver::new_hsd(problem, settings),
        other => return Err(format!("unknown method {other:?}")),
    }
    .map_err(|error| error.to_string())?;
    let solution = solver.solve();
    println!("status      {:?}", solution.status);
    if let Some(proof) = &solution.certificate {
        println!("certificate {proof:?}");
    }

    println!("objective   {:.16e}", solution.objective);
    println!("dual estimate  {:.16e}", solution.dual_objective);
    println!(
        "residuals   primal {:.16e}, dual {:.16e}, gap {:.16e}",
        solution.residuals.primal, solution.residuals.dual, solution.residuals.gap
    );
    println!(
        "iterations  {} ({} restarts, {precision} on {device})",
        solution.iterations, solution.restarts
    );
    println!("time        {:.9} s", solution.solve_time.as_secs_f64());

    if solution.status == Status::Optimal {
        write_point(&solution.x)?;
    }

    Ok(solution.status == Status::Optimal)
}

fn save_point(path: &str, names: &[String], x: &[f64]) -> std::io::Result<()> {
    use std::io::{BufWriter, Write};
    let mut file = BufWriter::new(std::fs::File::create_new(path)?);

    for (name, value) in names.iter().zip(x) {
        writeln!(file, "{name}\t{value}")?;
    }

    file.flush()
}

fn parse<T: std::str::FromStr>(flag: &str, text: &str) -> Result<T, String>
where
    T::Err: std::fmt::Display,
{
    text.parse()
        .map_err(|error| format!("{flag} {text:?}: {error}"))
}
