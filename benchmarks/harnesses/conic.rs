//! Warm-start latency for a hover tracking QP and accuracy on a clearance SOCP.
//!
//! `mpc` replays a trace of measured states at a stationary hover reference.
//! Only the dynamics right-hand side changes between solves. `export-mpc`
//! emits the same matrices and trace for external solver comparisons.
//! `keep-out` models a path through fixed, alternating clearance half-spaces.

use std::time::{Duration, Instant};

use jkopt::{Bounds, Csr, Problem, SecondOrderCone, Settings, Solver, Status};

const STATE: usize = 16;
const INPUT: usize = 4;
const DT: f64 = 0.1;
const GRAVITY: f64 = 9.81;

const DYNAMICS: &[(usize, usize, f64)] = &[
    (0, 3, DT),
    (1, 4, DT),
    (2, 5, DT),
    (3, 7, DT * GRAVITY),
    (4, 6, -DT * GRAVITY),
    (5, 12, DT * GRAVITY / 4.0),
    (5, 13, DT * GRAVITY / 4.0),
    (5, 14, DT * GRAVITY / 4.0),
    (5, 15, DT * GRAVITY / 4.0),
    (6, 9, DT),
    (7, 10, DT),
    (8, 11, DT),
    (9, 12, 0.3),
    (9, 13, -0.3),
    (9, 14, -0.3),
    (9, 15, 0.3),
    (10, 12, -0.3),
    (10, 13, -0.3),
    (10, 14, 0.3),
    (10, 15, 0.3),
    (11, 12, 0.1),
    (11, 13, -0.1),
    (11, 14, 0.1),
    (11, 15, -0.1),
];

const MOTOR_LAG: f64 = 0.5;

const STATE_WEIGHTS: [f64; STATE] = [
    16.0, 16.0, 24.0, 2.0, 2.0, 4.0, 7.0, 7.0, 4.0, 1.5, 1.5, 1.0, 0.2, 0.2, 0.2, 0.2,
];

const INPUT_WEIGHT: f64 = 0.5;
const MAX_INPUT: f64 = 0.35;

struct Hover {
    horizon: usize,
    dynamics: [[f64; STATE]; STATE],
}

impl Hover {
    fn new(horizon: usize) -> Self {
        let mut dynamics = [[0.0; STATE]; STATE];

        for (i, row) in dynamics.iter_mut().enumerate() {
            row[i] = if i < STATE - INPUT { 1.0 } else { MOTOR_LAG };
        }
        for &(row, column, value) in DYNAMICS {
            dynamics[row][column] = value;
        }
        Self { horizon, dynamics }
    }

    fn rows(&self) -> usize {
        self.horizon * STATE
    }

    fn vars(&self) -> usize {
        self.horizon * (STATE + INPUT)
    }

    fn rhs(&self, sample: u32) -> Vec<f64> {
        let phase = f64::from(sample) * 0.19;
        let mut state = [0.0; STATE];
        state[0] = 0.6 + 0.2 * phase.sin();
        state[1] = -0.4 + 0.15 * (0.7 * phase).cos();
        state[2] = 0.3 + 0.17 * (0.9 * phase).sin();
        state[3] = 0.08 * phase.cos();
        state[4] = 0.09 * (0.7 * phase).sin();
        state[8] = 0.06 * (0.4 * phase).sin();

        let mut rhs = vec![0.0; self.rows()];

        for (out, row) in rhs.iter_mut().zip(&self.dynamics) {
            *out = row.iter().zip(state).map(|(a, x)| a * x).sum();
        }

        rhs
    }

    fn problem(&self) -> Problem {
        let mut entries = Vec::new();
        let mut diagonal = Vec::new();

        let mut lower = vec![f64::NEG_INFINITY; self.vars()];

        let mut upper = vec![f64::INFINITY; self.vars()];

        for stage in 0..self.horizon {
            let state = stage * STATE;
            let input = self.rows() + stage * INPUT;
            let state_weight = if stage + 1 == self.horizon { 3.0 } else { 1.0 };

            for (component, row) in self.dynamics.iter().enumerate() {
                let index = state + component;
                entries.push((index, index, 1.0));
                diagonal.push((index, index, state_weight * STATE_WEIGHTS[component]));

                if stage > 0 {
                    for (column, &value) in row.iter().enumerate().filter(|(_, v)| **v != 0.0) {
                        entries.push((index, state - STATE + column, -value));
                    }
                }
            }

            for motor in 0..INPUT {
                let index = input + motor;
                entries.push((state + STATE - INPUT + motor, index, MOTOR_LAG - 1.0));
                diagonal.push((index, index, INPUT_WEIGHT));
                lower[index] = -MAX_INPUT;
                upper[index] = MAX_INPUT;
            }
        }
        let a = Csr::from_triplets(self.rows(), self.vars(), entries).expect("valid dynamics");
        let p = Csr::from_triplets(self.vars(), self.vars(), diagonal).expect("valid weights");

        Problem::minimize(
            vec![0.0; self.vars()],
            a,
            Bounds::equal_to(self.rhs(0)).expect("finite state"),
            Bounds::new(lower, upper).expect("valid input bounds"),
        )
        .expect("valid hover model")
        .with_quadratic(p)
        .expect("symmetric quadratic objective")
    }
}

fn export_mpc(hover: &Hover, steps: u32) {
    let problem = hover.problem();

    println!("shape\t{}\t{}", hover.vars(), hover.rows());
    for (kind, matrix) in [
        ("a", problem.constraints()),
        ("p", problem.quadratic().expect("hover cost")),
    ] {
        for row in 0..matrix.nrows() {
            let (indices, values) = matrix.row(row);

            for (column, value) in indices.iter().zip(values) {
                println!("{kind}\t{row}\t{column}\t{value:.17e}");
            }
        }
    }
    let bounds = problem.var_bounds();

    for (&lo, &hi) in bounds.lower().iter().zip(bounds.upper()) {
        println!("bounds\t{lo:.17e}\t{hi:.17e}");
    }

    for sample in 0..=steps {
        print!("rhs");
        for value in hover.rhs(sample) {
            print!("\t{value:.17e}");
        }

        println!();
    }
}

#[derive(Clone, Copy)]
enum Method {
    Direct,
    Pdhg,
}

impl Method {
    fn name(self) -> &'static str {
        match self {
            Self::Direct => "direct",
            Self::Pdhg => "pdhg",
        }
    }

    fn solver(self, problem: &Problem, settings: Settings) -> Result<Solver, String> {
        match self {
            Self::Direct => Solver::new_direct(problem, settings),
            Self::Pdhg => Solver::new(problem, settings),
        }
        .map_err(|error| error.to_string())
    }
}

fn quantile(values: &[f64], percent: usize) -> f64 {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    sorted[(sorted.len() * percent).div_ceil(100) - 1]
}

fn mpc(hover: &Hover, options: &Options) -> Result<(), String> {
    let problem = hover.problem();
    let rhs: Vec<_> = (1..=options.steps)
        .map(|sample| hover.rhs(sample))
        .collect();

    let mut samples = Vec::new();
    let mut failures = 0;

    println!(
        "method\tround\tvars\trows\tsteps\tfailed\tsetup_ms\tcold_ms\twarm_p50_ms\twarm_p95_ms\twarm_p99_ms\twarm_iters_p50\tzero_iterations"
    );
    for round in 1..=options.rounds {
        let setup = Instant::now();
        let mut solver = options.method.solver(&problem, options.settings.clone())?;
        let setup_ms = setup.elapsed().as_secs_f64() * 1e3;
        let cold = solver.solve();

        if cold.status != Status::Optimal {
            return Err(format!("cold solve failed: {:?}", cold.status));
        }

        let mut latencies = Vec::new();
        let mut iterations = Vec::new();
        let mut failed = 0;
        let mut zero_iterations = 0;

        for (index, values) in rhs.iter().enumerate() {
            let start = Instant::now();

            solver
                .set_row_bounds(Bounds::equal_to(values.clone()).expect("finite replay state"))
                .expect("unchanged dimensions");
            let solution = solver.solve();
            latencies.push(start.elapsed().as_secs_f64() * 1e3);
            failed += usize::from(solution.status != Status::Optimal);
            zero_iterations += usize::from(solution.iterations == 0);
            #[expect(clippy::cast_precision_loss, reason = "benchmark quantile output")]
            iterations.push(solution.iterations as f64);

            if solution.status != Status::Optimal {
                eprintln!(
                    "warm solve {} in round {round}: {:?}, residuals {:?}",
                    index + 1,
                    solution.status,
                    solution.residuals,
                );
                break;
            }
        }
        println!(
            "{}\t{round}\t{}\t{}\t{}\t{failed}\t{setup_ms:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.0}\t{zero_iterations}",
            options.method.name(),
            hover.vars(),
            hover.rows(),
            latencies.len(),
            cold.solve_time.as_secs_f64() * 1e3,
            quantile(&latencies, 50),
            quantile(&latencies, 95),
            quantile(&latencies, 99),
            quantile(&iterations, 50),
        );
        samples.extend(latencies);
        failures += failed;

        if failed > 0 {
            break;
        }
    }

    let p99 = quantile(&samples, 99);
    eprintln!(
        "hover QP: {} model variables, {} warm solves, {failures} failures, p99 {p99:.6} ms",
        hover.vars(),
        samples.len(),
    );
    if failures > 0 {
        return Err(format!("{failures} warm solves failed"));
    }

    if let Some(limit) = options.gate_ms
        && p99 >= limit
    {
        return Err(format!("warm p99 {p99:.6} ms must be below {limit} ms"));
    }
    Ok(())
}

fn keep_out(options: &Options) -> Result<(), String> {
    let segments = options.segments;
    let vars = 2 + 3 * segments;
    let rows = 4 * segments;
    let mut entries = Vec::new();

    let mut objective = vec![0.0; vars];

    let mut lower = vec![f64::NEG_INFINITY; vars];

    let mut upper = vec![f64::INFINITY; vars];
    let mut cones = Vec::new();

    lower[..2].fill(0.0);
    upper[..2].fill(0.0);

    let mut previous = 0;

    for segment in 0..segments {
        let row = 4 * segment;
        let position = 2 + 3 * segment;
        let length = position + 2;
        objective[length] = 1.0;

        if segment.is_multiple_of(2) {
            lower[position] = 1.0;
        } else {
            upper[position] = -1.0;
        }

        entries.extend([
            (row, length, 1.0),
            (row + 2, position, 1.0),
            (row + 2, previous, -1.0),
            (row + 3, position + 1, 1.0),
            (row + 3, previous + 1, -1.0),
        ]);
        cones.push(SecondOrderCone::new(row, vec![0.0, 1.0, 0.0, 0.0]).expect("valid cone"));
        previous = position;
    }

    let matrix = Csr::from_triplets(rows, vars, entries).expect("valid clearance matrix");
    let problem = Problem::minimize(
        objective,
        matrix,
        Bounds::free(rows),
        Bounds::new(lower, upper).expect("valid clearance bounds"),
    )
    .expect("valid clearance model")
    .with_cones(cones)
    .expect("disjoint cone rows");
    let mut solver = Solver::new(&problem, options.settings.clone()).map_err(|e| e.to_string())?;
    let solution = solver.solve();
    // Unit forward progress and alternating lateral clearances force at least
    // one unit of lateral travel first and two per segment thereafter.
    #[expect(clippy::cast_precision_loss, reason = "benchmark segment count")]
    let optimum = 2.0_f64.sqrt() + (segments - 1) as f64 * 5.0_f64.sqrt();
    let objective_error = (solution.objective - optimum).abs() / optimum;
    let mut previous = [0.0, 0.0];
    let mut max_violation = solution.x[0].abs().max(solution.x[1].abs());

    for (index, point) in solution.x[2..].as_chunks::<3>().0.iter().enumerate() {
        let side = if index.is_multiple_of(2) { 1.0 } else { -1.0 };
        let distance = 1.0_f64
            .hypot(point[0] - previous[0])
            .hypot(point[1] - previous[1]);
        max_violation = max_violation
            .max(1.0 - side * point[0])
            .max(distance - point[2]);

        previous = [point[0], point[1]];
    }

    println!(
        "vars\trows\tnnz\tcones\tstatus\titerations\tseconds\tprimal\tdual\tgap\tobjective_error\tmax_violation"
    );
    println!(
        "{vars}\t{rows}\t{}\t{segments}\t{:?}\t{}\t{:.6}\t{:.4e}\t{:.4e}\t{:.4e}\t{objective_error:.4e}\t{max_violation:.4e}",
        problem.constraints().nnz(),
        solution.status,
        solution.iterations,
        solution.solve_time.as_secs_f64(),
        solution.residuals.primal,
        solution.residuals.dual,
        solution.residuals.gap,
    );
    if solution.status != Status::Optimal
        || !objective_error.is_finite()
        || objective_error > options.settings.tolerance
        || max_violation > options.settings.tolerance
    {
        return Err(
            "clearance SOCP missed its status, feasibility, or objective target".to_owned(),
        );
    }
    Ok(())
}

struct Options {
    settings: Settings,
    horizon: usize,
    segments: usize,
    steps: u32,
    rounds: u32,
    method: Method,
    gate_ms: Option<f64>,
}

fn main() -> Result<(), String> {
    let mut args = std::env::args().skip(1).filter(|arg| arg != "--bench");
    let command = args.next().unwrap_or_else(|| "keep-out".to_owned());
    let mut options = Options {
        settings: Settings {
            time_limit: Some(Duration::from_secs(15)),
            ..Settings::default()
        },
        horizon: 10,
        segments: 1666,
        steps: 200,
        rounds: 5,
        method: Method::Direct,
        gate_ms: None,
    };

    while let Some(arg) = args.next() {
        let value = args.next().ok_or_else(|| format!("{arg} needs a value"))?;
        let bad = |error: &dyn std::fmt::Display| format!("{arg} {value:?}: {error}");

        match arg.as_str() {
            "--horizon" => options.horizon = value.parse().map_err(|e| bad(&e))?,
            "--segments" => options.segments = value.parse().map_err(|e| bad(&e))?,
            "--steps" => options.steps = value.parse().map_err(|e| bad(&e))?,
            "--rounds" => options.rounds = value.parse().map_err(|e| bad(&e))?,
            "--tolerance" => options.settings.tolerance = value.parse().map_err(|e| bad(&e))?,
            "--check-every" => options.settings.check_every = value.parse().map_err(|e| bad(&e))?,
            "--gate-ms" => options.gate_ms = Some(value.parse().map_err(|e| bad(&e))?),
            "--method" => {
                options.method = match value.as_str() {
                    "direct" => Method::Direct,
                    "pdhg" => Method::Pdhg,
                    _ => return Err(bad(&"expected direct or pdhg")),
                }
            }
            _ => return Err(format!("unknown option {arg}")),
        }
    }

    if options.horizon == 0 || options.segments == 0 || options.steps == 0 || options.rounds == 0 {
        return Err("horizon, segments, steps and rounds must be positive".to_owned());
    }

    if options
        .gate_ms
        .is_some_and(|limit| !limit.is_finite() || limit <= 0.0)
    {
        return Err("latency gate must be positive and finite".to_owned());
    }

    match command.as_str() {
        "mpc" => {
            options.settings.time_limit = Some(Duration::from_secs(1));
            mpc(&Hover::new(options.horizon), &options)
        }
        "export-mpc" => {
            export_mpc(&Hover::new(options.horizon), options.steps);
            Ok(())
        }
        "keep-out" => keep_out(&options),
        _ => Err(format!(
            "unknown benchmark {command:?}; expected mpc, keep-out, or export-mpc"
        )),
    }
}
