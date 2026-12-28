//! Solves the Maros–Mészáros problems in benchmarks/maros.tsv.
//!
//! Fetch the corpus with python3 -I scripts/fetch_benchmarks.py --suite maros.
//! The default run selects instances with fewer than 50,000 nonzeros in A
//! and the full symmetric Q. Use --parse-only to check every instance.
//! The hybrid method spends up to one tenth of the solve limit on the direct
//! backend, then gives the remaining solve time to a fresh PDHG session.

mod point;

use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use jkopt::{Precision, Problem, Settings, Solution, Solver, Status, parse_qps};

const SHIFT: f64 = 10.0;

#[derive(Clone, Copy)]
enum Backend {
    Auto,
    Pdhg,
    Direct,
}

struct Attempt {
    backend: Backend,
    setup: Duration,
    solution: Result<Solution, jkopt::SettingsError>,
}

impl Backend {
    fn solve(self, problem: &Problem, settings: Settings) -> Attempt {
        let start = Instant::now();
        let solver = match self {
            Self::Auto => Solver::new_auto(problem, settings),
            Self::Pdhg => Solver::new(problem, settings),
            Self::Direct => Solver::new_direct(problem, settings),
        };

        let setup = start.elapsed();
        Attempt {
            backend: self,
            setup,
            solution: solver.map(|mut solver| solver.solve()),
        }
    }

    fn name(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::Pdhg => "pdhg",
            Self::Direct => "direct",
        }
    }
}

#[derive(Clone, Copy)]
enum Method {
    Single(Backend),
    Hybrid,
}

impl Method {
    fn solve(self, problem: &Problem, settings: &Settings, limit: Duration) -> Attempt {
        if let Self::Single(backend) = self {
            return backend.solve(problem, settings.clone());
        }
        let mut direct_settings = settings.clone();
        direct_settings.time_limit = Some(limit / 10);
        let direct = Backend::Direct.solve(problem, direct_settings);
        let used = match &direct.solution {
            Ok(solution) if solution.status == Status::Optimal => return direct,
            Ok(solution) => solution.solve_time,
            Err(_) => Duration::ZERO,
        };

        let remaining = limit.saturating_sub(used);

        if remaining.is_zero() {
            return direct;
        }

        let mut pdhg_settings = settings.clone();
        pdhg_settings.time_limit = Some(remaining);
        let mut pdhg = Backend::Pdhg.solve(problem, pdhg_settings);
        pdhg.setup += direct.setup;

        if let Ok(first) = direct.solution {
            if let Ok(final_solution) = &mut pdhg.solution {
                final_solution.solve_time += first.solve_time;
                final_solution.iterations =
                    final_solution.iterations.saturating_add(first.iterations);

                final_solution.restarts = final_solution.restarts.saturating_add(first.restarts);
            } else {
                // Keep the point already reached if the fallback fails at setup.
                pdhg.solution = Ok(first);
                pdhg.backend = direct.backend;
            }
        }
        pdhg
    }

    fn name(self) -> &'static str {
        match self {
            Self::Single(backend) => backend.name(),
            Self::Hybrid => "hybrid",
        }
    }
}

struct Options {
    points: Option<PathBuf>,
    only: Option<String>,
    max_nnz: usize,
    parse_only: bool,
    time_limit: f64,
    method: Method,
    settings: Settings,
}

fn options() -> Result<Options, String> {
    let mut options = Options {
        points: None,
        only: None,
        max_nnz: 50_000,
        parse_only: false,
        time_limit: 10.0,
        method: Method::Single(Backend::Pdhg),
        settings: Settings::default(),
    };
    let mut args = std::env::args().skip(1).filter(|arg| arg != "--bench");

    while let Some(arg) = args.next() {
        if arg == "--parse-only" {
            options.parse_only = true;
            continue;
        }

        let value = args.next().ok_or_else(|| format!("{arg} needs a value"))?;
        let bad = |error: &dyn std::fmt::Display| format!("{arg} {value:?}: {error}");

        match arg.as_str() {
            "--points" => options.points = Some(value.into()),
            "--device" => {
                options.settings.device = match value.as_str() {
                    "cpu" => jkopt::Device::Cpu,
                    "wgpu" => jkopt::Device::Wgpu,
                    "cuda" => jkopt::Device::Cuda,
                    _ => return Err(bad(&"expected cpu, wgpu or cuda")),
                };
            }
            "--only" => options.only = Some(value),
            "--max-nnz" => options.max_nnz = value.parse().map_err(|error| bad(&error))?,
            "--time-limit" => options.time_limit = value.parse().map_err(|error| bad(&error))?,
            "--method" => {
                options.method = match value.as_str() {
                    "pdhg" => Method::Single(Backend::Pdhg),
                    "direct" => Method::Single(Backend::Direct),
                    "auto" => Method::Single(Backend::Auto),
                    "hybrid" => Method::Hybrid,
                    _ => return Err(bad(&"expected pdhg, direct, auto or hybrid")),
                };
            }
            "--tolerance" => {
                options.settings.tolerance = value.parse().map_err(|error| bad(&error))?;
            }
            "--iteration-limit" => {
                options.settings.iteration_limit = value.parse().map_err(|error| bad(&error))?;
            }
            "--check-every" => {
                options.settings.check_every = value.parse().map_err(|error| bad(&error))?;
            }
            "--precision" => {
                options.settings.precision = match value.as_str() {
                    "f32" => Precision::F32,
                    "f64" => Precision::F64,
                    _ => return Err(bad(&"expected f32 or f64")),
                };
            }
            _ => return Err(format!("unknown option {arg}")),
        }
    }
    #[cfg(not(feature = "direct"))]
    if !matches!(options.method, Method::Single(Backend::Pdhg)) && !options.parse_only {
        return Err(format!(
            "--method {} needs the direct feature",
            options.method.name()
        ));
    }
    if options.settings.device != jkopt::Device::Cpu
        && !matches!(options.method, Method::Single(Backend::Pdhg))
    {
        return Err("only PDHG supports GPU execution".into());
    }

    options.settings.time_limit = Some(
        Duration::try_from_secs_f64(options.time_limit)
            .map_err(|error| format!("--time-limit: {error}"))?,
    );
    Ok(options)
}

struct Instance<'a> {
    name: &'a str,
    rows: usize,
    cols: usize,
    nnz_a: usize,
    nnz_q: usize,
    objective: f64,
}

impl<'a> Instance<'a> {
    fn parse(line: &'a str) -> Result<Self, String> {
        let fields: Vec<_> = line.split('\t').collect();
        let &[
            name,
            rows,
            cols,
            nnz_a,
            nnz_q,
            objective,
            _archive,
            _member,
            _sha256,
        ] = fields.as_slice()
        else {
            return Err(format!("malformed manifest line: {line}"));
        };

        let size = |label, field: &str| {
            field
                .parse::<usize>()
                .map_err(|error| format!("{name}: {label}: {error}"))
        };
        Ok(Self {
            name,
            rows: size("rows", rows)?,
            cols: size("cols", cols)?,
            nnz_a: size("nnz_a", nnz_a)?,
            nnz_q: size("nnz_q", nnz_q)?,
            objective: objective
                .parse()
                .map_err(|error| format!("{name}: objective: {error}"))?,
        })
    }

    fn validate_shape(&self, problem: &Problem) -> Result<(), String> {
        let actual = (
            problem.num_rows(),
            problem.num_vars(),
            problem.constraints().nnz(),
            problem.quadratic().map_or(0, jkopt::Csr::nnz),
        );

        let expected = (self.rows, self.cols, self.nnz_a, self.nnz_q);

        if actual != expected {
            return Err(format!(
                "{}: parsed (rows, cols, nnz_a, nnz_q) {actual:?}, expected {expected:?}",
                self.name
            ));
        }
        Ok(())
    }
}

fn main() -> Result<(), String> {
    let options = options()?;
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let manifest = std::fs::read_to_string(root.join("benchmarks/maros.tsv"))
        .map_err(|error| format!("benchmarks/maros.tsv: {error}"))?;

    println!(
        "name\trows\tcols\tnnz_a\tnnz_q\tstatus\titerations\tsetup_seconds\tseconds\tprimal\tdual\tgap\tobjective\tobjective_error\tbackend"
    );
    let limit = options
        .settings
        .time_limit
        .expect("benchmark has a time limit");

    let (mut total, mut parsed, mut solved) = (0_u32, 0_u32, 0_u32);
    let mut log_time = 0.0;
    let mut worst_objective_error = 0.0_f64;

    for line in manifest.lines().skip(1) {
        let instance = Instance::parse(line)?;
        let name = instance.name;

        if options.only.as_deref().is_some_and(|only| only != name)
            || (!options.parse_only && instance.nnz_a + instance.nnz_q >= options.max_nnz)
        {
            continue;
        }

        total += 1;
        let path = root.join(format!(".cache/benchmarks/maros/{name}.qps"));
        let text = std::fs::read_to_string(&path).map_err(|error| {
            format!(
                "{}: {error}; run python3 -I scripts/fetch_benchmarks.py --suite maros",
                path.display()
            )
        })?;

        let prefix = format!(
            "{name}\t{}\t{}\t{}\t{}",
            instance.rows, instance.cols, instance.nnz_a, instance.nnz_q,
        );

        let model = match parse_qps(&text) {
            Ok(model) => model,
            Err(error) => {
                println!("{prefix}\tParseError: {error}\t\t\t\t\t\t\t\t\t");
                log_time += (options.time_limit + SHIFT).ln();
                continue;
            }
        };

        let problem = &model.problem;
        instance.validate_shape(problem)?;

        parsed += 1;

        if options.parse_only {
            println!("{prefix}\tParsed\t\t\t\t\t\t\t\t\t");
            continue;
        }

        let attempt = options.method.solve(problem, &options.settings, limit);
        let setup = attempt.setup.as_secs_f64();
        let backend = attempt.backend.name();
        let solution = match attempt.solution {
            Ok(solution) => solution,
            Err(error) => {
                println!("{prefix}\tSetupError: {error}\t\t{setup:.6}\t\t\t\t\t\t\t{backend}");
                log_time += (options.time_limit + SHIFT).ln();
                continue;
            }
        };

        let seconds = solution.solve_time.as_secs_f64();

        if let Some(dir) = &options.points {
            point::export_point(
                &dir.join(format!("{name}.tsv")),
                &model,
                &solution,
                setup + seconds,
            )
            .map_err(|e| format!("{name}: {e}"))?;
        }

        let objective_error =
            (solution.objective - instance.objective).abs() / instance.objective.abs().max(1.0);

        if solution.status == Status::Optimal {
            solved += 1;
            log_time += (seconds + SHIFT).ln();
            worst_objective_error = worst_objective_error.max(objective_error);
        } else {
            log_time += (options.time_limit + SHIFT).ln();
        }
        println!(
            "{prefix}\t{:?}\t{}\t{setup:.6}\t{seconds:.6}\t{:.2e}\t{:.2e}\t{:.2e}\t{:.10e}\t{objective_error:.2e}\t{backend}",
            solution.status,
            solution.iterations,
            solution.residuals.primal,
            solution.residuals.dual,
            solution.residuals.gap,
            solution.objective,
        );
    }

    if total == 0 {
        return Err("no instance matched".to_owned());
    }

    if options.parse_only {
        eprintln!("parsed {parsed}/{total} Maros–Mészáros instances");
        return if parsed == total {
            Ok(())
        } else {
            Err(format!("failed to parse {} instances", total - parsed))
        };
    }

    let mean = (log_time / f64::from(total)).exp() - SHIFT;
    eprintln!(
        "Maros–Mészáros {} {} tolerance {:e}, fewer than {} nonzeros, limit {} s: solved {solved}/{total}, SGM10 solve time {mean:.3} s, worst relative BPMPD objective error among solved {worst_objective_error:.2e}",
        options.method.name(),
        options.settings.precision,
        options.settings.tolerance,
        options.max_nnz,
        options.time_limit,
    );
    Ok(())
}
