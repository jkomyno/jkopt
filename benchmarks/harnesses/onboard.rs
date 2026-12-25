//! Simulated 50 and 200 Hz ticks. Measure the stack in a separate run on macOS.

use std::time::{Duration, Instant};

use jkopt_flight::onboard::{Observation, Onboard, Policy, Selection, Stop};
use jkopt_flight::{Controller, Link, Model, Scenario, State};

const RESERVE: Duration = Duration::from_micros(500);
const CAP: u64 = 8;

fn run(hz: usize, n: usize, horizon: usize, trial: usize, frames: usize, print: bool) {
    let dt = 1. / hz as f64;
    let period = Duration::from_secs_f64(dt);
    let model = Model {
        dt,
        drag: 0.06,
        effort: 0.5,
        ..Model::default()
    };

    let links: Vec<_> = (1..n)
        .map(|i| Link {
            agents: [i - 1, i],
            range: 3.5,
        })
        .collect();
    let replay = Controller::new(model, links.clone()).unwrap();
    let policy = Policy {
        max_age: period,
        min_quality: 0.75,
        reserve: RESERVE,
        attempt_limit: CAP,
    };
    let mut session = Onboard::new(model, links, policy).unwrap();
    let mut states: Vec<_> = (0..n)
        .map(|i| State {
            position: [0., 3. * i as f64, 0.],
            speed: 1.5,
            ..State::default()
        })
        .collect();

    for tick in 0..frames {
        let paths = [Scenario {
            positions: (1..=horizon)
                .map(|k| {
                    let t = (tick + k) as f64 * dt;
                    (0..n)
                        .rev()
                        .map(|j| {
                            let y = 3. * j as f64 + (t + j as f64).sin() * 0.2;
                            [1.6 * t, y, 0.05 * t]
                        })
                        .collect()
                })
                .collect(),
        }];

        let reading = Observation {
            states: &states,
            age: Duration::ZERO,
            quality: 1.,
        };
        let pressure = tick % 20 == 9;
        let budget = if pressure { RESERVE } else { period };
        let start = Instant::now();
        let report = session.tick(reading, &paths, &[], || {
            budget.saturating_sub(start.elapsed())
        });

        let elapsed = start.elapsed();
        let (source, step) = match report.selection {
            Selection::Fresh(frame) => ("fresh", frame),
            Selection::Previous(frame) => ("previous", frame),
            Selection::Coast(frame) => ("coast", frame),
            Selection::Unavailable => panic!("no verified command at tick {tick}: {report:?}"),
        };

        assert!(report.iterations <= report.attempts && report.attempts <= CAP);
        assert_eq!(report.stop == Stop::Accepted, source == "fresh");
        if pressure {
            assert_ne!(source, "fresh");
            assert_eq!(report.attempts, 0);
        }

        states = replay.replay(&states, &step.inputs, &[]).unwrap();
        assert_eq!(states, step.states);

        if print {
            let tracking = states
                .iter()
                .zip(paths[0].positions[0].iter().rev())
                .flat_map(|(state, target)| state.position.iter().zip(target))
                .map(|(x, y)| (x - y).powi(2))
                .sum::<f64>()
                / n as f64;

            println!(
                "{hz}\t{n}\t{horizon}\t{trial}\t{tick}\t{pressure}\t{:?}\t{source}\t{}\t{}\t{}\t{}\t{tracking:e}",
                report.stop,
                report.attempts,
                report.iterations,
                elapsed.as_nanos(),
                elapsed > budget,
            );
        }
    }
}

// Read only the dirty page count of this worker's stack. The parent samples it
// while the worker is parked, keeping the measurement tool off the measured stack.
fn stack(hz: usize, n: usize, horizon: usize, frames: usize) {
    use std::{process::Command, sync::mpsc, thread};

    let (send, receive) = mpsc::sync_channel(0);
    let (resume, wait) = mpsc::sync_channel(0);
    let worker = thread::spawn(move || {
        let marker = 0_u8;
        let address = std::ptr::from_ref(&marker).addr();
        send.send(address).unwrap();

        wait.recv().unwrap();

        run(hz, n, horizon, 0, frames, false);

        send.send(address).unwrap();

        wait.recv().unwrap();

        std::hint::black_box(&marker);
    });

    let [before, after] = [0, 1].map(|_| {
        let address = receive.recv().unwrap();
        let map = Command::new("vmmap")
            .args(["-wide", "-pages", &std::process::id().to_string()])
            .output()
            .expect("the stack measurement requires macOS vmmap");
        assert!(map.status.success());
        let pages = String::from_utf8_lossy(&map.stdout)
            .lines()
            .find_map(|line| {
                let mut fields = line.strip_prefix("Stack ")?.split_whitespace();
                let (low, high) = fields.next()?.split_once('-')?;
                let start = usize::from_str_radix(low, 16).ok()?;
                let end = usize::from_str_radix(high, 16).ok()?;

                if !(start..end).contains(&address) {
                    return None;
                }

                fields.nth(3)?.parse::<usize>().ok()
            })
            .expect("missing worker stack");
        resume.send(()).unwrap();

        pages
    });
    worker.join().unwrap();
    println!("{hz}\t{n}\t{horizon}\t{frames}\t{before}\t{after}");
}

fn main() {
    let measure_stack = std::env::args().any(|arg| arg == "--stack");
    let quick = std::env::args().any(|arg| arg == "--quick");
    let frames = if quick { 12 } else { 200 };

    if measure_stack {
        println!("hz\tagents\thorizon\tframes\tbefore_pages\tafter_pages");
    } else {
        println!(
            "hz\tagents\thorizon\ttrial\ttick\tpressure\tstop\tselection\tattempts\tupdates\twall_ns\tmiss\tmean_squared_distance"
        );
    }

    let mut cases = [
        (50, 2, 4),
        (200, 4, 4),
        (200, 2, 4),
        (50, 4, 4),
        (200, 4, 2),
    ];

    for trial in 0..if quick || measure_stack { 1 } else { 5 } {
        for (hz, n, horizon) in cases {
            if measure_stack {
                stack(hz, n, horizon, frames);
            } else {
                run(hz, n, horizon, trial, frames, true);
            }
        }
        cases.reverse();
    }
}
