//! Compare cold simplex with crossover from automatic LP selection and PDHG.
//! Each input is an MPS file. Integer restrictions are deliberately relaxed.
//!
//! With `--early`, each run instead has one absolute deadline that includes
//! setup. The modes are cold simplex, full PDHG, relaxed PDHG followed by
//! crossover and simplex, and a race of those two PDHG routes on two threads.
//! The race reports the first optimal route, or the first to finish if neither succeeds.

use jkopt::{
    BasisStatus, Control, Problem, Settings, SettingsError, Solution, Solver, Status, parse_mps,
};
use std::sync::mpsc::{self, RecvTimeoutError};
use std::thread;
use std::time::{Duration, Instant};

/// Accuracy every mode has to reach.
const TOLERANCE: f64 = 1e-8;
/// Time of each `--early` run, setup included.
const BUDGET: Duration = Duration::from_secs(1);
/// Tolerance of the relaxed PDHG seed.
const RELAXED: f64 = 1e-4;
/// Longest the relaxed PDHG seed may run.
const EARLY: Duration = Duration::from_millis(200);

/// What one mode produced.
struct Run {
    seed: Option<Solution>,
    pushes: u64,
    structural: usize,
    result: Solution,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let (flags, files): (Vec<_>, Vec<_>) = std::env::args().skip(1).partition(|a| a == "--early");
    let experiment = !flags.is_empty();

    println!(
        "name\ttrial\tmode\tseed_status\tseed_iterations\tpushes\tstructural\tstatus\titerations\tobjective\tprimal\tdual\tgap\twall_ms"
    );
    for file in files {
        let model = parse_mps(&std::fs::read_to_string(file)?)?;
        let p = &model.problem;
        let mut modes = if experiment {
            vec!["cold", "full", "early", "race"]
        } else {
            vec!["cold", "auto", "pdhg"]
        };

        for trial in 1..=3 {
            for &mode in &modes {
                let start = Instant::now();
                let (label, run) = if experiment {
                    timed(p, mode, start + BUDGET)?
                } else {
                    (mode, baseline(p, mode)?)
                };

                let elapsed = start.elapsed();

                print(&model.name, trial, label, &run, elapsed);
            }
            modes.rotate_left(1);
        }
    }
    Ok(())
}

/// The default modes, with separate budgets for the seed, crossover and simplex.
fn baseline(p: &Problem, mode: &str) -> Result<Run, SettingsError> {
    let settings = Settings {
        time_limit: Some(Duration::from_secs(1)),
        tolerance: TOLERANCE,
        ..Settings::default()
    };

    if mode == "cold" {
        return Ok(finish(&mut Solver::new_simplex(p, settings)?, None, 0));
    }

    let opts = Settings {
        time_limit: Some(Duration::from_millis(200)),
        tolerance: 1e-6,
        ..Settings::default()
    };
    let mut s = if mode == "auto" {
        Solver::new_auto(p, opts)?
    } else {
        Solver::new(p, opts)?
    };
    let seed = s.solve();
    let pushes = s.crossover(settings)?;

    Ok(finish(&mut s, Some(seed), pushes))
}

/// Runs one `--early` mode, all of it before `deadline`.
fn timed(
    p: &Problem,
    mode: &'static str,
    deadline: Instant,
) -> Result<(&'static str, Run), SettingsError> {
    let controls = [Control::new(), Control::new()];
    let [first, _] = &controls;

    on_time(deadline, &controls, || match mode {
        "cold" => Solver::new_simplex(p, limits(deadline, TOLERANCE, first))
            .map(|mut s| (mode, finish(&mut s, None, 0))),
        "full" => full(p, deadline, first).map(|run| (mode, run)),
        "early" => early(p, deadline, first).map(|run| (mode, run)),
        _ => race(p, deadline, &controls),
    })
}

/// Settings for a phase that starts now and has to end by `deadline`.
/// Phase limits exclude setup, so [`on_time`] enforces the deadline itself.
fn limits(deadline: Instant, tolerance: f64, control: &Control) -> Settings {
    Settings {
        time_limit: Some(deadline.saturating_duration_since(Instant::now())),
        tolerance,
        control: Some(control.clone()),
        ..Settings::default()
    }
}

/// Runs `f`, cancelling `controls` if it is still running at `deadline`.
/// Setup cannot be interrupted, so the cancellation takes effect after it.
fn on_time<R>(deadline: Instant, controls: &[Control], f: impl FnOnce() -> R) -> R {
    let (done, wait) = mpsc::channel::<()>();

    thread::scope(|scope| {
        scope.spawn(move || {
            let left = deadline.saturating_duration_since(Instant::now());

            if wait.recv_timeout(left) == Err(RecvTimeoutError::Timeout) {
                controls.iter().for_each(Control::cancel);
            }
        });
        let result = f();

        drop(done);
        result
    })
}

/// PDHG to the final tolerance, without crossover.
fn full(p: &Problem, deadline: Instant, control: &Control) -> Result<Run, SettingsError> {
    let mut s = Solver::new(p, limits(deadline, TOLERANCE, control))?;

    Ok(finish(&mut s, None, 0))
}

/// Relaxed PDHG for at most [`EARLY`], then crossover and simplex in turn.
fn early(p: &Problem, deadline: Instant, control: &Control) -> Result<Run, SettingsError> {
    let mut relaxed = limits(deadline, RELAXED, control);

    relaxed.time_limit = relaxed.time_limit.map(|left| left.min(EARLY));
    let mut s = Solver::new(p, relaxed)?;
    let seed = s.solve();
    let pushes = s.crossover(limits(deadline, TOLERANCE, control))?;

    // The shared deadline cancels simplex if crossover consumed its budget.
    Ok(finish(&mut s, Some(seed), pushes))
}

/// Races the early route against full PDHG. The first to reach optimality
/// cancels the other through its own control, and both are joined.
fn race(
    p: &Problem,
    deadline: Instant,
    [early_control, full_control]: &[Control; 2],
) -> Result<(&'static str, Run), SettingsError> {
    type Route = fn(&Problem, Instant, &Control) -> Result<Run, SettingsError>;

    let worker = |route: Route, own: &Control, rival: &Control| {
        let run = route(p, deadline, own);

        if run
            .as_ref()
            .is_ok_and(|run| run.result.status == Status::Optimal)
        {
            rival.cancel();
        }
        (run, Instant::now())
    };

    let ((early_run, early_end), (full_run, full_end)) = thread::scope(|scope| {
        let a = scope.spawn(|| worker(early, early_control, full_control));
        let b = scope.spawn(|| worker(full, full_control, early_control));

        (
            a.join().expect("early route panicked"),
            b.join().expect("full route panicked"),
        )
    });

    let mut routes = [
        ("race:early", early_run?, early_end),
        ("race:full", full_run?, full_end),
    ];

    routes.sort_by_key(|(_, run, end)| (run.result.status != Status::Optimal, *end));
    let [(label, run, _), _] = routes;

    Ok((label, run))
}

/// Counts the basic variables, if any, then solves.
fn finish(s: &mut Solver, seed: Option<Solution>, pushes: u64) -> Run {
    let structural = s.basis().map_or(0, |(vars, _)| {
        vars.iter().filter(|&&b| b == BasisStatus::Basic).count()
    });

    Run {
        seed,
        pushes,
        structural,
        result: s.solve(),
    }
}

fn print(name: &str, trial: u32, mode: &str, run: &Run, elapsed: Duration) {
    let (status, it) = run.seed.as_ref().map_or(("-".into(), 0), |p| {
        (format!("{:?}", p.status), p.iterations)
    });

    let r = &run.result;

    println!(
        "{name}\t{trial}\t{mode}\t{status}\t{it}\t{}\t{}\t{:?}\t{}\t{:.12e}\t{:.4e}\t{:.4e}\t{:.4e}\t{:.3}",
        run.pushes,
        run.structural,
        r.status,
        r.iterations,
        r.objective,
        r.residuals.primal,
        r.residuals.dual,
        r.residuals.gap,
        elapsed.as_secs_f64() * 1e3
    );
}
