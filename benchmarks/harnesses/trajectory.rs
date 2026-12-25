//! Matched controller calls. Every method sees the same observations, even after failures.

#[path = "trajectory/funnel.rs"]
mod funnel;
#[path = "trajectory/seeds.rs"]
mod seeds;

use jkopt::flight::{Controller, Model, Scenario, State};
use jkopt::trajectory::Method;
use jkopt::{Device, SqpSettings};
use std::time::{Duration, Instant};

const TICKS: usize = 6;

fn sample(n: usize, count: usize, tick: usize, horizon: usize) -> (Vec<State>, Vec<Scenario>) {
    let now = tick as f64 * 0.5;
    let states = (0..n)
        .map(|i| State {
            position: [now, 3. * i as f64],
            speed: 0.5,
            heading: 0.,
        })
        .collect();

    let paths = (0..count)
        .map(|s| {
            let offset = 0.05 * (2. * s as f64 + 1. - count as f64);
            let positions = (1..=horizon)
                .map(|k| {
                    let x = now + 0.6 * k as f64 + offset;
                    (0..n).rev().map(|j| [x, 3. * j as f64]).collect()
                })
                .collect();
            Scenario { positions }
        })
        .collect();
    (states, paths)
}

fn run(method: Method, n: usize, count: usize, reuse: bool) {
    let model = Model {
        drag: 0.05,
        ..Model::default()
    };
    let mut controller = Controller::new(model, vec![]).unwrap().with_method(method);
    let mut accepted = 0;

    for tick in 0..TICKS {
        if !reuse {
            controller.reset();
        }

        let (states, paths) = sample(n, count, tick, 3);
        let settings = SqpSettings {
            time_limit: Some(Duration::from_millis(250)),
            ..SqpSettings::default()
        };

        let seeded = controller.warm_start().is_some();
        let start = Instant::now();
        let plan = controller.step(&states, &paths, &[], settings);
        let micros = start.elapsed().as_micros();
        let (status, cost) = match plan {
            Ok(p) => {
                accepted += 1;
                assert_eq!(seeded, p.warm_started);
                ("accepted".to_string(), p.cost)
            }
            Err(e) => (format!("{e:?}"), f64::NAN),
        };

        let report = controller.last_report();
        let steps = report.map_or_else(|| "NA".to_string(), |r| r.iterations.to_string());
        let kkt = report.map_or(f64::NAN, |r| r.kkt_residual);
        let violation = report.map_or(f64::NAN, |r| r.violation);
        println!(
            "{method:?}\t{n}\t{count}\t{reuse}\t{tick}\t{seeded}\t{status}\t{steps}\t{kkt:e}\t{violation:e}\t{cost:e}\t{micros}"
        );
    }
    eprintln!("{method:?} agents={n} scenarios={count} reuse={reuse} accepted={accepted}/{TICKS}");
}

fn dimensions() {
    use jkopt_flight as spatial;

    let pitch = 0.3_f64;
    let (sin, cos) = pitch.sin_cos();
    let rotate = |[x, y]: [f64; 2]| [cos * x, y, sin * x];

    println!(
        "agents\thorizon\tdimensions\ttrial\tstatus\tsteps\tkkt\tviolation\tcost\tmicroseconds"
    );

    for n in [1, 2, 4] {
        let (states, paths) = sample(n, 1, 0, 3);
        let inclined: Vec<_> = states
            .iter()
            .map(|state| spatial::State {
                position: rotate(state.position),
                speed: state.speed,
                heading: state.heading,
                pitch,
            })
            .collect();

        let rising = spatial::Scenario {
            positions: paths[0]
                .positions
                .iter()
                .map(|frame| frame.iter().copied().map(rotate).collect())
                .collect(),
        };

        let mut planar = Controller::new(
            Model {
                drag: 0.05,
                ..Model::default()
            },
            vec![],
        )
        .unwrap();

        let mut fleet = spatial::Controller::new(
            spatial::Model {
                drag: 0.05,
                ..spatial::Model::default()
            },
            vec![],
        )
        .unwrap();

        for trial in 0..7 {
            let mut reference = None;

            for dimension in if trial % 2 == 0 { [2, 3] } else { [3, 2] } {
                let settings = SqpSettings {
                    time_limit: Some(Duration::from_millis(250)),
                    ..SqpSettings::default()
                };

                planar.reset();
                fleet.reset();

                let start = Instant::now();
                let (result, report) = if dimension == 2 {
                    (
                        planar.step(&states, &paths, &[], settings).map(|p| p.cost),
                        planar.last_report(),
                    )
                } else {
                    (
                        fleet
                            .step(&inclined, std::slice::from_ref(&rising), &[], settings)
                            .map(|p| p.cost),
                        fleet.last_report(),
                    )
                };

                let micros = start.elapsed().as_micros();

                let (status, cost) = match result {
                    Ok(cost) => {
                        let other = reference.get_or_insert(cost);
                        assert!((cost - *other).abs() <= 1e-6);
                        ("accepted".to_string(), cost)
                    }
                    Err(error) => (format!("{error:?}"), f64::NAN),
                };

                let steps = report.map_or_else(|| "NA".to_string(), |r| r.iterations.to_string());
                let kkt = report.map_or(f64::NAN, |r| r.kkt_residual);
                let violation = report.map_or(f64::NAN, |r| r.violation);
                println!(
                    "{n}\t3\t{dimension}\t{trial}\t{status}\t{steps}\t{kkt:e}\t{violation:e}\t{cost:e}\t{micros}"
                );
            }
        }
    }
}

fn scaling() {
    use jkopt::trajectory::profile::{self, Path};

    let quick = std::env::args().any(|arg| arg == "--quick");

    println!(
        "agents\thorizon\tpath\ttrial\tstatus\tsteps\tkkt\tviolation\tcost\tderivatives\tjacobian_us\tqp_calls\tqp_us\twall_us"
    );

    for n in [1, 2, 4, 8, 16] {
        for h in [3, 10, 20] {
            let (states, paths) = sample(n, 1, 0, h);
            let model = Model {
                drag: 0.05,
                ..Model::default()
            };
            let mut controller = Controller::new(model, vec![]).unwrap();

            for trial in 0..=if quick { 1 } else { 5 } {
                let mut paired = None;
                let mut order = [(Path::Forward, "forward"), (Path::Structured, "structured")];

                if trial % 2 == 0 {
                    order.reverse();
                }

                for (path, label) in order {
                    let settings = SqpSettings {
                        time_limit: Some(Duration::from_secs(2)),
                        ..SqpSettings::default()
                    };

                    controller.reset();

                    let start = Instant::now();
                    let (result, times) =
                        profile::measure(path, || controller.step(&states, &paths, &[], settings));

                    let wall = start.elapsed().as_micros();

                    if trial == 0 {
                        continue;
                    }

                    let (status, cost) = match result {
                        Ok(p) => {
                            assert!(p.cost.is_finite());
                            let other = paired.get_or_insert(p.cost);
                            assert!((p.cost - *other).abs() <= 1e-6);
                            assert!(p.roles.iter().copied().eq((0..n).rev()));

                            ("accepted".to_string(), p.cost)
                        }
                        Err(e) => (format!("{e:?}"), f64::NAN),
                    };

                    let report = controller.last_report();
                    let steps =
                        report.map_or_else(|| "NA".to_string(), |r| r.iterations.to_string());

                    let kkt = report.map_or(f64::NAN, |r| r.kkt_residual);
                    let violation = report.map_or(f64::NAN, |r| r.violation);
                    let jac = times.jacobian.as_micros();
                    let qp = times.qp.as_micros();

                    println!(
                        "{n}\t{h}\t{label}\t{trial}\t{status}\t{steps}\t{kkt:e}\t{violation:e}\t{cost:e}\t{}\t{jac}\t{}\t{qp}\t{wall}",
                        times.evaluations, times.subproblems
                    );
                }
            }
        }
    }
}

fn check_plan(
    model: jkopt_flight::Model,
    controller: &jkopt_flight::Controller,
    states: &[jkopt_flight::State],
    path: &jkopt_flight::Scenario,
    plan: &jkopt_flight::Plan,
) -> f64 {
    let n = states.len();
    assert!(plan.roles.iter().copied().eq((0..n).rev()));
    assert_eq!(plan.steps.len(), path.positions.len());
    let mut previous = states;
    let mut cost = 0.;
    let mut clearance = f64::INFINITY;

    for (step, targets) in plan.steps.iter().zip(&path.positions) {
        let after = controller.replay(previous, &step.inputs, &[]).unwrap();
        assert_eq!(after, step.states);
        for (i, state) in after.iter().enumerate() {
            let u = step.inputs[i];
            cost += model.effort
                * (u.thrust * u.thrust + u.turn_rate * u.turn_rate + u.pitch_rate * u.pitch_rate);

            for (p, t) in state.position.iter().zip(targets[plan.roles[i]]) {
                cost += (p - t).powi(2);
            }

            for j in 0..i {
                let relative = |x: &[jkopt_flight::State]| {
                    std::array::from_fn::<_, 3, _>(|k| x[i].position[k] - x[j].position[k])
                };
                let a = relative(previous);
                let b = relative(&after);

                for (p, q) in [(a, a), (a, b), (b, b)] {
                    let product = p.iter().zip(q).map(|(x, y)| x * y).sum::<f64>();
                    clearance = clearance.min(product - model.separation.powi(2));
                }
            }
        }

        previous = &step.states;
    }

    assert!(clearance >= 0. && (plan.cost - cost).abs() < 1e-10);

    clearance
}

fn compare(
    case: &str,
    model: jkopt_flight::Model,
    links: &[jkopt_flight::Link],
    states: &[jkopt_flight::State],
    paths: &[jkopt_flight::Scenario],
    quick: bool,
) {
    use jkopt_flight::{
        Controller,
        distributed::{Options, Planner},
    };
    let mut central = Controller::new(model, links.to_vec()).unwrap();
    let mut distributed = Planner::new(model, links.to_vec(), Options::default()).unwrap();
    let n = states.len();
    let h = paths[0].positions.len();

    for trial in 0..=if quick { 1 } else { 5 } {
        let mut first = None;

        for split in [trial % 2 == 0, trial % 2 != 0] {
            let settings = SqpSettings {
                time_limit: Some(Duration::from_secs(2)),
                ..Default::default()
            };

            central.reset();
            distributed.reset();

            let start = Instant::now();
            let result = if split {
                distributed.step(states, paths, &[], settings)
            } else {
                central.step(states, paths, &[], settings)
            };

            let wall = start.elapsed().as_micros();
            let name = if split { "admm" } else { "central" };
            let (stats, kkt, violation) = if split {
                let r = distributed.last_report();
                (
                    format!(
                        "{}\t{}\t{}\t{}\t{}\t{}\t{:e}\t{:e}\t{:e}",
                        r.outer,
                        r.rounds,
                        r.sessions,
                        r.solves,
                        r.local_iterations,
                        r.sweeps,
                        r.primal,
                        r.dual,
                        r.step
                    ),
                    f64::NAN,
                    f64::NAN,
                )
            } else {
                let report = central.last_report();
                (
                    ["NA"; 9].join("\t"),
                    report.map_or(f64::NAN, |r| r.kkt_residual),
                    report.map_or(f64::NAN, |r| r.violation),
                )
            };

            let (status, cost, steps, slack) = match result {
                Ok(p) => {
                    let slack = check_plan(model, &central, states, &paths[0], &p);

                    if let Some(other) = first.replace(p.cost) {
                        assert!((p.cost - other).abs() <= 1e-6);
                    }

                    if case != "formation" {
                        assert!((p.cost - 0.185 * n as f64).abs() <= 1e-6);
                    }

                    (
                        "accepted".to_string(),
                        p.cost,
                        p.iterations.to_string(),
                        slack,
                    )
                }
                Err(e) => {
                    let count = central
                        .last_report()
                        .map_or_else(|| "NA".to_string(), |r| r.iterations.to_string());
                    (format!("{e:?}"), f64::NAN, count, f64::NAN)
                }
            };

            if trial > 0 {
                println!(
                    "{case}\t{n}\t{h}\t{trial}\t{name}\t{status}\t{steps}\t{kkt:e}\t{violation:e}\t{stats}\t{slack:e}\t{cost:e}\t{wall}"
                );
            }
        }
    }
}

fn comparison_header() {
    println!(
        "case\tagents\thorizon\ttrial\tmethod\tstatus\tsteps\tkkt\tviolation\touter\trounds\tsessions\tsolves\tqp_iters\tsweeps\tprimal\tdual\tstep\tmin_bernstein_slack\tcost\twall_us"
    );
}

fn binding() {
    use jkopt_flight::{Link, Model, Scenario, State};
    let quick = std::env::args().any(|arg| arg == "--quick");
    comparison_header();

    let model = Model {
        max_turn: 0.,
        max_pitch_rate: 0.,
        ..Model::default()
    };

    for n in [4, 8, 16] {
        for case in ["separation", "mixed", "links"] {
            let mut states = Vec::new();
            let mut links = vec![];
            let mut targets = vec![];

            for i in 0..n {
                let left = i % 2 == 0;
                let out = case == "links" || (case == "mixed" && i / 2 % 2 == 1);
                let x = if left { 0. } else { 2. };
                let y = (i / 2) as f64 * 5.;
                let heading = if left == out {
                    std::f64::consts::PI
                } else {
                    0.
                };
                states.push(State {
                    position: [x, y, 0.],
                    heading,
                    ..State::default()
                });
                targets.push([x + heading.cos() * 0.9, y, 0.]);

                if !left && out {
                    links.push(Link {
                        agents: [i - 1, i],
                        range: 3.,
                    });
                }
            }
            targets.reverse();
            let paths = [Scenario {
                positions: vec![targets],
            }];
            compare(case, model, &links, &states, &paths, quick);
        }
    }
}

fn formation(distributed: bool) {
    use jkopt_flight as spatial;

    let quick = std::env::args().any(|arg| arg == "--quick");

    if distributed {
        comparison_header();
    } else {
        println!("agents\thorizon\ttrial\tstatus\tsteps\tkkt\tviolation\tcost\twall_us");
    }

    for n in [4, 8, 16] {
        let model = spatial::Model {
            dt: 0.2,
            drag: 0.03,
            effort: 0.5,
            ..spatial::Model::default()
        };

        let links: Vec<_> = (1..n)
            .map(|i| spatial::Link {
                agents: [i - 1, i],
                range: 3.2,
            })
            .collect();

        let states: Vec<_> = (0..n)
            .map(|i| spatial::State {
                position: [0., 2.5 * i as f64, 0.],
                speed: 0.8,
                ..spatial::State::default()
            })
            .collect();

        let mut controller = spatial::Controller::new(model, links.clone()).unwrap();

        for h in [5, 10] {
            let paths = [spatial::Scenario {
                positions: (1..=h)
                    .map(|k| {
                        let t = model.dt * k as f64;
                        (0..n)
                            .rev()
                            .map(|j| {
                                let shift = if j % 2 == 0 { 0.04 } else { -0.04 };
                                [0.9 * t, 2.5 * j as f64 + shift * t * t, 0.03 * t * t]
                            })
                            .collect()
                    })
                    .collect(),
            }];

            if distributed {
                if h == 10 {
                    compare("formation", model, &links, &states, &paths, quick);
                }

                continue;
            }

            for trial in 0..=if quick { 1 } else { 5 } {
                let settings = SqpSettings {
                    time_limit: Some(Duration::from_secs(2)),
                    ..SqpSettings::default()
                };

                controller.reset();

                let start = Instant::now();
                let result = controller.step(&states, &paths, &[], settings);
                let wall = start.elapsed().as_micros();

                if trial == 0 {
                    continue;
                }

                let (status, cost) = match result {
                    Ok(p) => {
                        assert!(p.roles.iter().copied().eq((0..n).rev()));
                        ("accepted".to_string(), p.cost)
                    }
                    Err(e) => (format!("{e:?}"), f64::NAN),
                };

                let report = controller.last_report();
                let steps = report.map_or_else(|| "NA".to_string(), |r| r.iterations.to_string());
                let kkt = report.map_or(f64::NAN, |r| r.kkt_residual);
                let violation = report.map_or(f64::NAN, |r| r.violation);
                println!(
                    "{n}\t{h}\t{trial}\t{status}\t{steps}\t{kkt:e}\t{violation:e}\t{cost:e}\t{wall}"
                );
            }
        }
    }
}

fn main() {
    if std::env::args().any(|arg| arg == "--funnel") {
        funnel::run();
        return;
    }

    if std::env::args().any(|arg| arg == "--seeds") {
        seeds::run();
        return;
    }

    if std::env::args().any(|arg| arg == "--adaptive") {
        seeds::adaptive();
        return;
    }

    if std::env::args().any(|arg| arg == "--binding") {
        binding();
        return;
    }

    if std::env::args().any(|arg| arg == "--distributed") {
        formation(true);
        return;
    }

    if std::env::args().any(|arg| arg == "--formation") {
        formation(false);
        return;
    }

    if std::env::args().any(|arg| arg == "--scaling") {
        scaling();
        return;
    }

    if std::env::args().any(|arg| arg == "--dimensions") {
        dimensions();
        return;
    }

    println!(
        "method\tagents\tscenarios\treuse\ttick\tseeded\tstatus\tsteps\tkkt\tviolation\tcost\tmicroseconds"
    );

    for method in [Method::Sqp, Method::Scp(Device::Cpu)] {
        for n in [1, 2, 4] {
            for count in [1, 2, 4] {
                for reuse in [false, true] {
                    run(method, n, count, reuse);
                }
            }
        }
    }
}
