//! Receding-horizon control of a 3D double integrator as a sequence of LPs.
//!
//! Each closed-loop step solves an ℓ1 tracking problem over a horizon of `N`
//! stages, applies the first input, and moves on. Only the initial-state
//! bounds change between steps, so the sequence measures what a session buys:
//! `cold` builds a new solver every step, `warm` keeps one session and
//! continues from the previous solution, and `shifted` also advances that
//! solution by one stage first.
//!
//! Run `cargo bench --bench mpc -- --horizons 10,20,50 --precision f32`.

use std::time::{Duration, Instant};

use jkopt::{Bounds, Csr, Precision, Problem, Settings, Solution, Solver, Status};

const DT: f64 = 0.1;
const INPUT_WEIGHT: f64 = 0.1;
const TRACKING_WEIGHTS: [f64; 6] = [1.0, 1.0, 1.0, 0.1, 0.1, 0.1];
const MAX_SPEED: f64 = 5.0;
const MAX_INPUT: f64 = 3.0;
const START: [f64; 6] = [5.0, -3.0, 2.0, 0.0, 0.0, 0.0];

/// Where each stage's variables and rows live.
#[derive(Clone, Copy)]
struct Layout {
    horizon: usize,
}

impl Layout {
    /// State `k` in `0..=N`: position then velocity.
    fn state(self, k: usize) -> usize {
        6 * k
    }

    /// Input `k` in `0..N`.
    fn input(self, k: usize) -> usize {
        6 * (self.horizon + 1) + 3 * k
    }

    /// Tracking error bound for state `k` in `1..=N`.
    fn tracking(self, k: usize) -> usize {
        self.input(self.horizon) + 6 * (k - 1)
    }

    /// Input magnitude bound for input `k` in `0..N`.
    fn effort(self, k: usize) -> usize {
        self.tracking(self.horizon + 1) + 3 * k
    }

    fn vars(self) -> usize {
        self.effort(self.horizon)
    }

    /// Dynamics rows linking state `k` to state `k + 1`.
    fn dynamics_row(self, k: usize) -> usize {
        6 * k
    }

    /// The two rows per component bounding the tracking error of state `k`.
    fn tracking_row(self, k: usize) -> usize {
        6 * self.horizon + 12 * (k - 1)
    }

    /// The two rows per component bounding input `k`.
    fn effort_row(self, k: usize) -> usize {
        18 * self.horizon + 6 * k
    }

    fn rows(self) -> usize {
        24 * self.horizon
    }
}

fn problem(layout: Layout, initial: [f64; 6]) -> Problem {
    let n = layout.horizon;
    let mut entries = Vec::new();

    for k in 0..n {
        let (now, next, input, row) = (
            layout.state(k),
            layout.state(k + 1),
            layout.input(k),
            layout.dynamics_row(k),
        );

        for i in 0..3 {
            // p' = p + dt v + dt²/2 u
            entries.push((row + i, next + i, 1.0));
            entries.push((row + i, now + i, -1.0));
            entries.push((row + i, now + 3 + i, -DT));
            entries.push((row + i, input + i, -DT * DT / 2.0));
            // v' = v + dt u
            entries.push((row + 3 + i, next + 3 + i, 1.0));
            entries.push((row + 3 + i, now + 3 + i, -1.0));
            entries.push((row + 3 + i, input + i, -DT));
        }
    }
    for k in 1..=n {
        for (i, weight) in TRACKING_WEIGHTS.into_iter().enumerate() {
            // |w x| <= s, tracking the origin.
            let row = layout.tracking_row(k) + 2 * i;
            entries.push((row, layout.state(k) + i, weight));
            entries.push((row, layout.tracking(k) + i, -1.0));
            entries.push((row + 1, layout.state(k) + i, -weight));
            entries.push((row + 1, layout.tracking(k) + i, -1.0));
        }
    }
    for k in 0..n {
        for i in 0..3 {
            // |u| <= t
            let row = layout.effort_row(k) + 2 * i;
            entries.push((row, layout.input(k) + i, 1.0));
            entries.push((row, layout.effort(k) + i, -1.0));
            entries.push((row + 1, layout.input(k) + i, -1.0));
            entries.push((row + 1, layout.effort(k) + i, -1.0));
        }
    }
    let constraints =
        Csr::from_triplets(layout.rows(), layout.vars(), entries).expect("valid matrix");

    let mut objective = vec![0.0; layout.vars()];
    objective[layout.tracking(1)..layout.effort(0)].fill(1.0);
    objective[layout.effort(0)..].fill(INPUT_WEIGHT);

    let mut row_lower = vec![f64::NEG_INFINITY; layout.rows()];
    row_lower[..6 * n].fill(0.0);
    let row_upper = vec![0.0; layout.rows()];

    Problem::minimize(
        objective,
        constraints,
        Bounds::new(row_lower, row_upper).expect("valid row bounds"),
        var_bounds(layout, initial),
    )
    .expect("valid problem")
}

fn var_bounds(layout: Layout, initial: [f64; 6]) -> Bounds {
    let n = layout.horizon;

    let mut lower = vec![f64::NEG_INFINITY; layout.vars()];

    let mut upper = vec![f64::INFINITY; layout.vars()];
    lower[..6].copy_from_slice(&initial);
    upper[..6].copy_from_slice(&initial);

    for k in 1..=n {
        let state = layout.state(k);
        lower[state + 3..state + 6].fill(-MAX_SPEED);
        upper[state + 3..state + 6].fill(MAX_SPEED);
    }
    lower[layout.input(0)..layout.input(n)].fill(-MAX_INPUT);
    upper[layout.input(0)..layout.input(n)].fill(MAX_INPUT);
    lower[layout.tracking(1)..].fill(0.0);
    Bounds::new(lower, upper).expect("valid variable bounds")
}

/// Advances a solution by one stage, repeating the final stage.
fn shift(layout: Layout, solution: &Solution) -> (Vec<f64>, Vec<f64>) {
    let n = layout.horizon;
    let (mut x, mut y) = (solution.x.clone(), solution.y.clone());
    let advance = |values: &mut [f64],
                   block: &dyn Fn(usize) -> usize,
                   first: usize,
                   last: usize,
                   width: usize| {
        for k in first..last {
            values.copy_within(block(k + 1)..block(k + 1) + width, block(k));
        }
    };
    advance(&mut x, &|k| layout.state(k), 0, n, 6);
    advance(&mut x, &|k| layout.input(k), 0, n - 1, 3);
    advance(&mut x, &|k| layout.tracking(k), 1, n, 6);
    advance(&mut x, &|k| layout.effort(k), 0, n - 1, 3);
    advance(&mut y, &|k| layout.dynamics_row(k), 0, n - 1, 6);
    advance(&mut y, &|k| layout.tracking_row(k), 1, n, 12);
    advance(&mut y, &|k| layout.effort_row(k), 0, n - 1, 6);

    (x, y)
}

/// Applies the first input to the plant, with a small seeded disturbance.
fn plant(state: [f64; 6], input: &[f64], noise: &mut u64) -> [f64; 6] {
    let mut next = state;

    for i in 0..3 {
        next[i] = state[i] + DT * state[3 + i] + DT * DT / 2.0 * input[i];
        next[3 + i] = state[3 + i] + DT * input[i];
    }

    for value in &mut next {
        *noise = noise
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);

        #[allow(clippy::cast_precision_loss)]
        let unit = (*noise >> 11) as f64 / (1_u64 << 53) as f64;
        *value += 0.01 * (2.0 * unit - 1.0);
    }
    next
}

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Cold,
    Warm,
    Shifted,
}

struct Run {
    solved: usize,
    iterations: Vec<f64>,
    solve_ms: Vec<f64>,
    setup_ms: Vec<f64>,
}

type Method = fn(&Problem, Settings) -> Result<Solver, jkopt::SettingsError>;

fn closed_loop(
    layout: Layout,
    settings: &Settings,
    mode: Mode,
    steps: usize,
    method: Method,
) -> Result<Run, String> {
    let mut run = Run {
        solved: 0,
        iterations: Vec::new(),
        solve_ms: Vec::new(),
        setup_ms: Vec::new(),
    };

    let mut state = START;
    let mut noise = 42_u64;
    let mut session: Option<Solver> = None;
    let mut previous: Option<Solution> = None;

    for _ in 0..steps {
        let setup = Instant::now();
        let mut solver = match session.take() {
            Some(mut solver) if mode != Mode::Cold => {
                solver
                    .set_var_bounds(var_bounds(layout, state))
                    .expect("same dimensions");
                solver
            }
            _ => method(&problem(layout, state), settings.clone()).map_err(|e| e.to_string())?,
        };

        if let (Mode::Shifted, Some(previous)) = (mode, &previous) {
            let (x, y) = shift(layout, previous);
            solver.warm_start(&x, &y).expect("same dimensions");
        }

        run.setup_ms.push(setup.elapsed().as_secs_f64() * 1e3);

        let solution = solver.solve();
        run.solved += usize::from(solution.status == Status::Optimal);
        #[allow(clippy::cast_precision_loss)]
        run.iterations.push(solution.iterations as f64);
        run.solve_ms.push(solution.solve_time.as_secs_f64() * 1e3);

        let input = layout.input(0);
        state = plant(state, &solution.x[input..input + 3], &mut noise);
        previous = Some(solution);
        session = Some(solver);
    }

    Ok(run)
}

/// The value below which `fraction` of the samples fall.
fn quantile(samples: &[f64], fraction: f64) -> f64 {
    let mut sorted = samples.to_vec();
    sorted.sort_by(f64::total_cmp);
    #[allow(
        clippy::cast_precision_loss,
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss
    )]
    let index = ((sorted.len() - 1) as f64 * fraction).round() as usize;
    sorted[index]
}

fn main() -> Result<(), String> {
    let mut method: Method = Solver::new;
    let mut horizons = vec![10, 20, 50];
    let mut steps = 40;
    let mut settings = Settings {
        time_limit: Some(Duration::from_secs(10)),
        ..Settings::default()
    };
    let mut args = std::env::args().skip(1).filter(|arg| arg != "--bench");

    while let Some(arg) = args.next() {
        let value = args.next().ok_or_else(|| format!("{arg} needs a value"))?;
        let bad = |error: &dyn std::fmt::Display| format!("{arg} {value:?}: {error}");

        match arg.as_str() {
            "--method" => {
                method = match value.as_str() {
                    "pdhg" => Solver::new,
                    "simplex" => Solver::new_simplex,
                    "auto" => Solver::new_auto,
                    _ => return Err(bad(&"expected auto, pdhg or simplex")),
                }
            }
            "--horizons" => {
                horizons = value
                    .split(',')
                    .map(|n| n.parse().map_err(|e| bad(&e)))
                    .collect::<Result<_, _>>()?;
            }
            "--steps" => steps = value.parse().map_err(|e| bad(&e))?,
            "--tolerance" => settings.tolerance = value.parse().map_err(|e| bad(&e))?,
            "--check-every" => settings.check_every = value.parse().map_err(|e| bad(&e))?,
            "--precision" => {
                settings.precision = match value.as_str() {
                    "f32" => Precision::F32,
                    "f64" => Precision::F64,
                    _ => return Err(bad(&"expected f32 or f64")),
                }
            }
            _ => return Err(format!("unknown option {arg}")),
        }
    }

    if horizons.iter().any(|&n| n < 2) || steps == 0 {
        return Err("horizons must be at least 2 and steps at least 1".to_owned());
    }

    println!(
        "horizon\tvars\trows\tnnz\tprecision\tmode\tsolved\titerations_p50\titerations_p95\tsolve_ms_p50\tsolve_ms_p95\tsetup_ms_p50"
    );
    for horizon in horizons {
        let layout = Layout { horizon };
        let nnz = problem(layout, START).constraints().nnz();

        for (mode, name) in [
            (Mode::Cold, "cold"),
            (Mode::Warm, "warm"),
            (Mode::Shifted, "shifted"),
        ] {
            let run = closed_loop(layout, &settings, mode, steps, method)?;
            // The first step of a session is a cold solve; leave it out of
            // the warm statistics so they describe steady state.
            let skip = usize::from(mode != Mode::Cold && steps > 1);
            println!(
                "{horizon}\t{}\t{}\t{nnz}\t{}\t{name}\t{}/{steps}\t{:.0}\t{:.0}\t{:.3}\t{:.3}\t{:.3}",
                layout.vars(),
                layout.rows(),
                settings.precision,
                run.solved,
                quantile(&run.iterations[skip..], 0.5),
                quantile(&run.iterations[skip..], 0.95),
                quantile(&run.solve_ms[skip..], 0.5),
                quantile(&run.solve_ms[skip..], 0.95),
                quantile(&run.setup_ms[skip..], 0.5),
            );
        }
    }
    Ok(())
}
