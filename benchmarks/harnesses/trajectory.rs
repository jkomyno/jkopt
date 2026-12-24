//! Matched controller calls. Every method sees the same observations, even after failures.

use jkopt::flight::{Controller, Model, Scenario, State};
use jkopt::trajectory::Method;
use jkopt::{Device, SqpSettings};
use std::time::{Duration, Instant};

const TICKS: usize = 6;

fn sample(n: usize, count: usize, tick: usize) -> (Vec<State>, Vec<Scenario>) {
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
            let positions = (1..=3)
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

        let (states, paths) = sample(n, count, tick);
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

fn main() {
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
