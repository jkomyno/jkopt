//! Solves the Netlib LPs or checks certificates with `--suite infeasible`.
//!
//! Run `python3 scripts/fetch_benchmarks.py` first, then
//! `cargo bench --bench netlib -- --tier 1 --precision f32`. One TSV row per
//! instance goes to standard output and a summary to standard error. To run
//! on a GPU, build with its feature and name the device:
//! `cargo bench --bench netlib --features wgpu -- --device wgpu --precision f32`.

mod point;

use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use jkopt::{Certificate, Device, Precision, Settings, Solver, Status};

/// Shift of the shifted geometric mean, in seconds (Mittelmann's convention).
const SHIFT: f64 = 10.0;

enum Suite {
    Netlib,
    Infeasible,
}

struct Options {
    suite: Suite,
    method: fn(&jkopt::Problem, Settings) -> Result<Solver, jkopt::SettingsError>,
    tier: u32,
    only: Option<String>,
    points: Option<PathBuf>,
    rays: Option<PathBuf>,
    generated_dir: Option<PathBuf>,
    time_limit: f64,
    settings: Settings,
}

fn options() -> Result<Options, String> {
    let mut options = Options {
        suite: Suite::Netlib,
        method: Solver::new,
        tier: 0,
        only: None,
        points: None,
        rays: None,
        generated_dir: None,
        time_limit: 10.0,
        settings: Settings::default(),
    };
    let mut args = std::env::args().skip(1).filter(|arg| arg != "--bench");

    while let Some(arg) = args.next() {
        let value = args.next().ok_or_else(|| format!("{arg} needs a value"))?;
        let bad = |error: &dyn std::fmt::Display| format!("{arg} {value:?}: {error}");

        match arg.as_str() {
            "--suite" => {
                options.suite = match value.as_str() {
                    "netlib" => Suite::Netlib,
                    "infeasible" => Suite::Infeasible,
                    _ => return Err(bad(&"expected netlib or infeasible")),
                };
            }
            "--method" => {
                options.method = match value.as_str() {
                    "pdhg" => Solver::new,
                    "hsd" => Solver::new_hsd,
                    "simplex" => Solver::new_simplex,
                    "auto" => Solver::new_auto,
                    _ => return Err(bad(&"expected auto, hsd, pdhg or simplex")),
                }
            }
            "--tier" => options.tier = value.parse().map_err(|e| bad(&e))?,
            "--generated-dir" => options.generated_dir = Some(value.into()),
            "--rays" => options.rays = Some(value.into()),
            "--points" => options.points = Some(value.into()),
            "--only" => options.only = Some(value),
            "--time-limit" => options.time_limit = value.parse().map_err(|e| bad(&e))?,
            "--tolerance" => options.settings.tolerance = value.parse().map_err(|e| bad(&e))?,
            "--check-every" => options.settings.check_every = value.parse().map_err(|e| bad(&e))?,
            "--threads" => options.settings.threads = value.parse().map_err(|e| bad(&e))?,
            "--device" => {
                options.settings.device = match value.as_str() {
                    "cpu" => Device::Cpu,
                    "wgpu" => Device::Wgpu,
                    "cuda" => Device::Cuda,
                    _ => return Err(bad(&"expected cpu, wgpu or cuda")),
                }
            }
            "--precision" => {
                options.settings.precision = match value.as_str() {
                    "f32" => Precision::F32,
                    "f64" => Precision::F64,
                    _ => return Err(bad(&"expected f32 or f64")),
                }
            }
            _ => return Err(format!("unknown option {arg}")),
        }
    }

    options.settings.time_limit = Some(
        Duration::try_from_secs_f64(options.time_limit)
            .map_err(|e| format!("--time-limit: {e}"))?,
    );
    Ok(options)
}

fn check_infeasible(root: &Path, options: &Options) -> Result<(), String> {
    let manifest = include_str!("../infeasible.tsv");
    let mut total = 0;
    let mut verified = 0;

    println!("name\trows\tcols\tnnz\tstatus\titerations\trestarts\tseconds\tverified");
    for line in manifest.lines().skip(1) {
        let fields: Vec<_> = line.split('\t').collect();
        let &[name, rows, cols, nnz, _, _] = fields.as_slice() else {
            return Err(format!("malformed manifest line: {line}"));
        };

        if options.only.as_deref().is_some_and(|only| only != name) {
            continue;
        }

        let path = root.join(format!(".cache/benchmarks/infeasible/{name}.mps"));
        let text = std::fs::read_to_string(&path).map_err(|error| {
            format!(
                "{}: {error}; run scripts/fetch_benchmarks.py --suite infeasible",
                path.display()
            )
        })?;
        let model = jkopt::parse_mps(&text).map_err(|error| format!("{name}: {error}"))?;
        let problem = &model.problem;
        let dimensions = [
            problem.num_rows(),
            problem.num_vars(),
            problem.constraints().nnz(),
        ];

        if dimensions.map(|v| v.to_string()) != [rows, cols, nnz] {
            return Err(format!("{name}: dimensions differ from the manifest"));
        }

        let mut solver = (options.method)(problem, options.settings.clone())
            .map_err(|error| format!("{name}: {error}"))?;
        let solution = solver.solve();
        let valid = match (solution.status, &solution.certificate) {
            (Status::Infeasible, Some(cert @ Certificate::Infeasible { y })) => {
                if let Some(dir) = &options.rays {
                    let path = dir.join(format!("{name}.tsv"));
                    let file = std::fs::File::create_new(&path)
                        .map_err(|e| format!("{}: {e}", path.display()))?;
                    let mut out = BufWriter::new(file);

                    for (row, value) in model.row_names.iter().zip(y) {
                        writeln!(out, "{row}\t{value}").map_err(|e| e.to_string())?;
                    }

                    out.flush().map_err(|e| e.to_string())?;
                }

                cert.verify(problem)
            }
            _ => false,
        };

        total += 1;

        if valid {
            verified += 1;
        }
        println!(
            "{name}\t{rows}\t{cols}\t{nnz}\t{:?}\t{}\t{}\t{:.6}\t{valid}",
            solution.status,
            solution.iterations,
            solution.restarts,
            solution.solve_time.as_secs_f64()
        );
    }

    if total == 0 {
        return Err("no instance matched".to_owned());
    }
    eprintln!(
        "{} on {}, tolerance {:e}, limit {} s: verified {verified}/{total} infeasibility certificates",
        options.settings.precision,
        options.settings.device,
        options.settings.tolerance,
        options.time_limit,
    );
    if verified != total {
        return Err("some infeasible instances lacked a valid certificate".to_owned());
    }
    Ok(())
}

fn main() -> Result<(), String> {
    let options = options()?;
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));

    if let Suite::Infeasible = options.suite {
        if options.points.is_some() || options.generated_dir.is_some() {
            return Err("--points and --generated-dir require the feasible suite".into());
        }
        return check_infeasible(root, &options);
    }

    if options.rays.is_some() {
        return Err("--rays requires --suite infeasible".into());
    }

    let (inputs, manifest_path) = match &options.generated_dir {
        Some(dir) => (dir.clone(), dir.join("cases.tsv")),
        None => (
            root.join(".cache/benchmarks/netlib"),
            root.join("benchmarks/netlib.tsv"),
        ),
    };
    let manifest = std::fs::read_to_string(&manifest_path)
        .map_err(|error| format!("{}: {error}", manifest_path.display()))?;

    println!(
        "name\trows\tcols\tnnz\tstatus\titerations\trestarts\tseconds\tprimal\tdual\tgap\tobjective\tobjective_error"
    );
    let (mut total, mut solved) = (0_u32, 0_u32);
    let mut false_positives = 0;
    let (mut log_time, mut log_iterations) = (0.0, 0.0);
    let mut worst_objective_error = 0.0_f64;

    for line in manifest.lines().skip(1) {
        let fields: Vec<&str> = line.split('\t').collect();
        let &[name, tier, _rows, _cols, _nnz, reference, _sha256] = fields.as_slice() else {
            return Err(format!("malformed manifest line: {line}"));
        };
        let tier: u32 = tier.parse().map_err(|e| format!("{name}: tier: {e}"))?;
        let reference: f64 = reference
            .parse()
            .map_err(|e| format!("{name}: objective: {e}"))?;

        if tier > options.tier || options.only.as_deref().is_some_and(|only| only != name) {
            continue;
        }

        if name.is_empty()
            || !name
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"-_.".contains(&b))
        {
            return Err(format!("invalid instance name {name:?}"));
        }

        let path = inputs.join(format!("{name}.mps"));
        let text = std::fs::read_to_string(&path).map_err(|error| {
            format!(
                "{}: {error}; run scripts/fetch_benchmarks.py",
                path.display()
            )
        })?;

        total += 1;
        let model = match jkopt::parse_mps(&text) {
            Ok(model) => model,
            Err(error) => {
                println!("{name}\t\t\t\tParseError: {error}\t\t\t\t\t\t\t\t");
                log_time += (options.time_limit + SHIFT).ln();
                continue;
            }
        };

        let problem = &model.problem;
        let start = Instant::now();
        let mut solver = (options.method)(problem, options.settings.clone())
            .map_err(|error| error.to_string())?;
        let solution = solver.solve();

        if let Some(dir) = &options.points {
            let seconds = start.elapsed().as_secs_f64();
            point::export_point(&dir.join(format!("{name}.tsv")), &model, &solution, seconds)
                .map_err(|e| format!("{name}: {e}"))?;
        }

        if matches!(solution.status, Status::Infeasible | Status::Unbounded) {
            false_positives += 1;
        }

        let objective_error = (solution.objective - reference).abs() / reference.abs().max(1.0);
        // An unsolved instance is charged the full time limit (PAR-1).
        let seconds = solution.solve_time.as_secs_f64();

        if solution.status == Status::Optimal {
            solved += 1;
            log_time += (seconds + SHIFT).ln();
            worst_objective_error = worst_objective_error.max(objective_error);
        } else {
            log_time += (options.time_limit + SHIFT).ln();
        }

        #[allow(clippy::cast_precision_loss)]
        {
            log_iterations += (solution.iterations as f64 + SHIFT).ln();
        }

        println!(
            "{name}\t{}\t{}\t{}\t{:?}\t{}\t{}\t{seconds:.4}\t{:.2e}\t{:.2e}\t{:.2e}\t{:.10e}\t{objective_error:.2e}",
            problem.num_rows(),
            problem.num_vars(),
            problem.constraints().nnz(),
            solution.status,
            solution.iterations,
            solution.restarts,
            solution.residuals.primal,
            solution.residuals.dual,
            solution.residuals.gap,
            solution.objective,
        );
    }

    if total == 0 {
        return Err("no instance matched".to_owned());
    }

    let mean = |log_sum: f64| (log_sum / f64::from(total)).exp() - SHIFT;
    eprintln!(
        "{} on {} tolerance {:e}, tier <= {}, limit {} s: solved {solved}/{total}, \
         SGM10 time {:.3} s, SGM10 iterations {:.0}, worst objective error among solved {:.2e}",
        options.settings.precision,
        options.settings.device,
        options.settings.tolerance,
        options.tier,
        options.time_limit,
        mean(log_time),
        mean(log_iterations),
        worst_objective_error,
    );
    if false_positives > 0 {
        return Err(format!(
            "{false_positives} feasible LPs reported infeasible or unbounded"
        ));
    }
    Ok(())
}
