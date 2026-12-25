//! Paired seed and multiple shooting trials. Setup and independent replay are untimed.

use super::{TICKS, sample};
use jkopt::flight::{Controller, Model, Plan, Scenario, SeedPolicy, SeedSource, State};
use jkopt::trajectory::{self, Adaptation, Dual, Method, Report, Shooting, Terms, Trajectory};
use jkopt::{Bounds, Device, SqpSettings, SqpStatus};
use std::num::NonZeroUsize;
use std::time::{Duration, Instant};

const METHODS: [Method; 2] = [Method::Sqp, Method::Scp(Device::Cpu)];
const METRICS: &str = "status\tsteps\tkkt\tviolation\tcost\treplay_cost\tfirst_control\twall_us";

fn trials() -> usize {
    std::env::var("JKOPT_TRAJECTORY_TRIALS").map_or(1, |s| {
        s.parse::<NonZeroUsize>()
            .expect("JKOPT_TRAJECTORY_TRIALS must be a positive integer")
            .get()
    })
}

fn pilot() -> bool {
    std::env::var("JKOPT_TRAJECTORY_PILOT").is_ok_and(|s| s == "1")
        || std::env::args().any(|arg| arg == "--quick")
}

pub(super) fn settings() -> SqpSettings {
    SqpSettings {
        time_limit: Some(Duration::from_millis(250)),
        ..SqpSettings::default()
    }
}

pub(super) fn model() -> Model {
    Model {
        drag: 0.05,
        ..Model::default()
    }
}

fn controller(method: Method) -> Controller {
    Controller::new(model(), vec![])
        .unwrap()
        .with_method(method)
}

fn metrics(report: Option<&Report>, result: Result<(f64, f64), String>, wall: u128) -> String {
    let (status, replay, first) = match result {
        Ok((cost, control)) => {
            let report = report.expect("an accepted solve has diagnostics");
            assert_eq!(report.status, SqpStatus::Converged);
            assert!(report.violation <= settings().tolerance);
            assert!(report.kkt_residual <= settings().tolerance);
            assert!((cost - report.objective).abs() <= 1e-10 * (1. + cost.abs()));

            ("accepted".to_string(), cost, control)
        }
        Err(reason) => (reason, f64::NAN, f64::NAN),
    };

    let steps = report.map_or_else(|| "NA".to_string(), |r| r.iterations.to_string());
    let kkt = report.map_or(f64::NAN, |r| r.kkt_residual);
    let violation = report.map_or(f64::NAN, |r| r.violation);
    let cost = report.map_or(f64::NAN, |r| r.objective);

    format!("{status}\t{steps}\t{kkt:e}\t{violation:e}\t{cost:e}\t{replay:e}\t{first:e}\t{wall}")
}

pub(super) fn replay(states: &[State], paths: &[Scenario], plan: &Plan) -> (f64, f64) {
    assert!(plan.roles.iter().copied().eq((0..states.len()).rev()));
    assert_eq!(plan.steps.len(), paths[0].positions.len());

    let mut previous = states;
    let mut effort = 0.;

    let mut losses = vec![0.; paths.len()];

    for (k, step) in plan.steps.iter().enumerate() {
        for (i, &u) in step.inputs.iter().enumerate() {
            let state = model().advance(previous[i], u);
            assert_eq!(state, step.states[i]);
            effort += u.thrust * u.thrust + u.turn_rate * u.turn_rate;

            for (loss, path) in losses.iter_mut().zip(paths) {
                let [x, y] = path.positions[k][plan.roles[i]];
                *loss += (state.position[0] - x).powi(2) + (state.position[1] - y).powi(2);
            }
        }

        previous = &step.states;
    }

    let cost = model().effort * effort + losses.into_iter().fold(0., f64::max);
    assert!((cost - plan.cost).abs() <= 1e-10 * (1. + cost));

    (cost, plan.steps[0].inputs[0].thrust)
}

fn flight(controller: &mut Controller, states: &[State], paths: &[Scenario]) -> String {
    let settings = settings();
    let start = Instant::now();
    let result = controller.step(states, paths, &[], settings);
    let wall = start.elapsed().as_micros();
    let checked = result
        .map(|plan| replay(states, paths, &plan))
        .map_err(|error| format!("{error:?}"));

    metrics(controller.last_report(), checked, wall)
}

#[derive(Debug, Clone, Copy)]
enum Forecast {
    Translated,
    Step,
}

#[derive(Debug, Clone, Copy)]
enum Start {
    Cold,
    Shifted,
    Gated,
}

fn series(
    trial: usize,
    method: Method,
    horizon: usize,
    forecast: Forecast,
    n: usize,
    count: usize,
) {
    let mut group = [
        (Start::Cold, controller(method)),
        (
            Start::Shifted,
            controller(method).with_seed_policy(SeedPolicy::Shifted),
        ),
        (
            Start::Gated,
            controller(method).with_seed_policy(SeedPolicy::Gated),
        ),
    ];
    group.rotate_left((trial + n + count) % 3);

    for tick in 0..TICKS {
        let (states, mut paths) = sample(n, count, tick, horizon);

        if matches!(forecast, Forecast::Step) {
            // Change the forecast speed from 0.6 to 0.4 to 0.7 m/s, holding observations fixed.
            let delta = [0., -0.2, 0.1][tick / 2];

            for path in &mut paths {
                for (k, frame) in path.positions.iter_mut().enumerate() {
                    for target in frame {
                        target[0] += delta * (k + 1) as f64;
                    }
                }
            }
        }

        let mut initial = None;

        for (order, (policy, controller)) in group.iter_mut().enumerate() {
            if matches!(policy, Start::Cold) {
                controller.reset();
            }

            let row = flight(controller, &states, &paths);
            let source = controller.last_seed();

            if tick == 0
                && let Some(report) = controller.last_report()
                && report.status == SqpStatus::Converged
            {
                assert_eq!(source, Some(SeedSource::Cold));
                assert_eq!(*initial.get_or_insert(report), report);
            }

            let source = source.map_or_else(|| "NA".to_string(), |s| format!("{s:?}"));
            println!(
                "{trial}\t{method:?}\t{horizon}\t{forecast:?}\t{n}\t{count}\t{tick}\t{order}\t{policy:?}\t{source}\t{row}"
            );
        }
        group.rotate_left(1);
    }
}

pub(super) fn run() {
    println!(
        "trial\tmethod\thorizon\tforecast\tagents\tscenarios\ttick\torder\tpolicy\tsource\t{METRICS}"
    );
    let quick = pilot();

    for trial in 0..trials() {
        for horizon in [3, 10, 20] {
            let sizes: &[usize] = match (quick, horizon) {
                (true, _) => &[1],
                (_, 3) => &[1, 2, 4],
                _ => &[1, 2],
            };

            for forecast in [Forecast::Translated, Forecast::Step] {
                for method in METHODS {
                    for &n in sizes {
                        for &count in sizes {
                            series(trial, method, horizon, forecast, n, count);
                        }
                    }
                }
            }
        }
    }
}

struct Pendulum;

impl trajectory::Model for Pendulum {
    fn dynamics(&self, _: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
        next[1] = x[1] + 0.2 * (u[0] - x[0].sin_cos().0 - 0.1 * x[1]);
        next[0] = x[0] + 0.2 * next[1];
    }

    fn stage(&self, _: usize, _: &[Dual], u: &[Dual], next: &[Dual], terms: &mut Terms) {
        terms.cost(0.05 * u[0].square() + 0.5 * next[0].square() + 0.125 * next[1].square());
    }

    fn terminal(&self, x: &[Dual], terms: &mut Terms) {
        terms.cost(x[0].square() + 0.25 * x[1].square());
    }
}

fn pendulum_replay(
    [mut angle, mut rate]: [f64; 2],
    solution: &trajectory::Solution,
) -> Result<(f64, f64), String> {
    let report = &solution.report;

    if report.status != SqpStatus::Converged {
        return Err(format!("Stopped({:?})", report.status));
    }

    if report.violation > settings().tolerance {
        return Err("InfeasibleReplay".to_string());
    }

    let mut cost = 0.;
    assert_eq!(solution.controls.len(), solution.states.len());

    for (&u, state) in solution.controls.iter().zip(&solution.states) {
        assert!((-2. ..=2.).contains(&u));
        rate += 0.2 * (u - angle.sin() - 0.1 * rate);
        angle += 0.2 * rate;
        assert!((angle - state[0]).abs() < 1e-12 && (rate - state[1]).abs() < 1e-12);
        cost += 0.05 * u * u + 0.5 * angle * angle + 0.125 * rate * rate;
    }

    cost += angle * angle + 0.25 * rate * rate;

    Ok((cost, solution.controls[0]))
}

fn adaptation(adaptive: bool, stats: Option<&Adaptation>) -> String {
    if adaptive && stats.is_none() {
        return "NA\tNA".to_string();
    }

    let resets = stats.map_or(0, |s| s.resets);
    let switch = stats
        .and_then(|s| s.condensed_at)
        .map_or_else(|| "NA".to_string(), |step| step.to_string());

    format!("{resets}\t{switch}")
}

fn pairs(trial: usize, method: Method, horizon: usize, span: NonZeroUsize) {
    let shooting = Shooting::Multiple(span);
    let first = (trial + horizon + span.get()).is_multiple_of(2);
    let order = [first, !first];

    let prefix = format!("{trial}\t{method:?}\t{horizon}\t{span}");

    for n in [1, 2] {
        let (states, paths) = sample(n, 1, 0, horizon);

        for (position, adaptive) in order.into_iter().enumerate() {
            let mut c = if adaptive {
                controller(method).with_adaptive_shooting(span)
            } else {
                controller(method).with_shooting(shooting)
            };

            let row = flight(&mut c, &states, &paths);
            let stats = adaptation(adaptive, c.last_adaptation());
            println!("{prefix}\tflight_{n}\t{position}\t{adaptive}\t{stats}\t{row}");
        }
    }

    let seed = vec![0.; horizon];
    let bounds = Bounds::new(vec![-2.], vec![2.]).unwrap();

    for (case, initial) in [("small", [0.2, 0.]), ("large", [1.2, -0.4])] {
        let problem = Trajectory {
            model: &Pendulum,
            initial: &initial,
            controls: &bounds,
            scenarios: 0,
            shooting,
        };

        if trial == 0 && method == Method::Sqp && span == NonZeroUsize::MIN {
            trajectory::check_derivatives(&problem, &seed);
        }

        for (position, adaptive) in order.into_iter().enumerate() {
            let settings = settings();
            let start = Instant::now();
            let result = if adaptive {
                problem
                    .solve_adaptive(&seed, method, settings)
                    .map(|(s, a)| (s, Some(a)))
            } else {
                problem.solve(&seed, method, settings).map(|s| (s, None))
            };

            let wall = start.elapsed().as_micros();

            let (stats, row) = match result {
                Ok((solution, stats)) => {
                    let check = pendulum_replay(initial, &solution);
                    (
                        adaptation(adaptive, stats.as_ref()),
                        metrics(Some(&solution.report), check, wall),
                    )
                }
                Err(e) => (
                    "NA\tNA".to_string(),
                    metrics(None, Err(format!("{e:?}")), wall),
                ),
            };

            println!("{prefix}\tpendulum_{case}\t{position}\t{adaptive}\t{stats}\t{row}");
        }
    }
}

pub(super) fn adaptive() {
    println!(
        "trial\tmethod\thorizon\tspan\tcase\torder\tadaptive\tresets\tcondensed_at\t{METRICS}"
    );

    let horizons: &[usize] = if pilot() { &[3] } else { &[3, 5, 10] };

    for trial in 0..trials() {
        for &horizon in horizons {
            for span in [NonZeroUsize::MIN, NonZeroUsize::new(2).unwrap()] {
                for method in METHODS {
                    pairs(trial, method, horizon, span);
                }
            }
        }
    }
}
