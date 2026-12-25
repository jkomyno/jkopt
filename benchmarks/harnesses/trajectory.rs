//! Matched controller calls. Every method sees the same observations, even after failures.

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

fn formation() {
    use jkopt_flight as spatial;

    let quick = std::env::args().any(|arg| arg == "--quick");

    println!("agents\thorizon\ttrial\tstatus\tsteps\tkkt\tviolation\tcost\twall_us");

    for n in [4, 8, 16] {
        let model = spatial::Model {
            dt: 0.2,
            drag: 0.03,
            effort: 0.5,
            ..spatial::Model::default()
        };

        let links = (1..n)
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

        let mut controller = spatial::Controller::new(model, links).unwrap();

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
    if std::env::args().any(|arg| arg == "--formation") {
        formation();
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
