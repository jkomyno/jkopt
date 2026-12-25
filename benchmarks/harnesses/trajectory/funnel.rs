//! Paired SQP controller calls. Only the controllers carry state across observations.

use super::{TICKS, sample, seeds};
use jkopt::flight::{Controller, Disc, Plan, Scenario, State, Zone, clears_chord};
use jkopt::trajectory::profile;
use jkopt::{SqpGlobalization, SqpStatus};
use std::num::NonZeroUsize;
use std::time::Instant;

struct Observation {
    states: Vec<State>,
    paths: Vec<Scenario>,
    discs: Vec<Disc>,
    zones: Vec<Zone>,
}

impl Observation {
    fn new(n: usize, count: usize, tick: usize) -> Self {
        let (states, paths) = sample(n, count, tick, 3);
        Self {
            states,
            paths,
            discs: vec![],
            zones: vec![],
        }
    }

    fn check_intervals(&self, plan: &Plan) {
        let diff = |a: [f64; 2], b: [f64; 2]| [a[0] - b[0], a[1] - b[1]];
        let mut previous = self.states.as_slice();
        let separation = seeds::model().separation;

        for (k, step) in plan.steps.iter().enumerate() {
            for (i, (a, b)) in previous.iter().zip(&step.states).enumerate() {
                for j in 0..i {
                    assert!(clears_chord(
                        diff(a.position, previous[j].position),
                        diff(b.position, step.states[j].position),
                        separation,
                        separation
                    ));
                }

                for d in &self.discs {
                    assert!(clears_chord(
                        diff(a.position, d.center),
                        diff(b.position, d.center),
                        d.radius,
                        d.radius
                    ));
                }
                for zone in &self.zones {
                    zone.check_interval(k, a.position, b.position)
                        .expect("zone clearance");
                }
            }
            previous = &step.states;
        }
    }

    fn measure(&self, controller: &mut Controller, blocked: bool) -> String {
        let settings = seeds::settings();
        let budget = settings.time_limit.expect("bounded controller call");
        let limit = budget.as_millis();
        let step_limit = settings.iteration_limit;
        let tolerance = settings.tolerance;

        let started = Instant::now();
        let (result, times) = profile::measure_auto(|| {
            controller.step_with_zones(
                &self.states,
                &self.paths,
                &self.discs,
                &self.zones,
                settings,
            )
        });

        let elapsed = started.elapsed();
        let within_budget = elapsed <= budget;
        let wall = elapsed.as_micros();

        let source = controller
            .last_seed()
            .map_or_else(|| "NA".to_string(), |s| format!("{s:?}"));

        let report = controller.last_report();
        let accepted = result.is_ok() && within_budget;
        let (status, replay, thrust, turn) = match result {
            Ok(plan) => {
                assert!(!blocked, "blocked chord unexpectedly accepted");
                self.check_intervals(&plan);

                let report = report.expect("an accepted plan has diagnostics");
                let (cost, thrust) = seeds::replay(&self.states, &self.paths, &plan);
                assert_eq!(report.status, SqpStatus::Converged);
                assert!(
                    report.kkt_residual <= tolerance && report.violation <= tolerance,
                    "{report:?}"
                );
                assert!(
                    (report.objective - cost).abs() <= 1e-10 * (1. + cost),
                    "{report:?}"
                );

                (
                    "Converged".to_string(),
                    cost,
                    thrust,
                    plan.steps[0].inputs[0].turn_rate,
                )
            }
            Err(error) => (format!("{error:?}"), f64::NAN, f64::NAN, f64::NAN),
        };

        let iterations = report.map_or_else(|| "NA".to_string(), |r| r.iterations.to_string());
        let kkt = report.map_or(f64::NAN, |r| r.kkt_residual);
        let violation = report.map_or(f64::NAN, |r| r.violation);
        let objective = report.map_or(f64::NAN, |r| r.objective);

        if !within_budget {
            controller.reset();
        }

        format!(
            "{source}\t{limit}\t{step_limit}\t{tolerance:e}\t{within_budget}\t{status}\t{accepted}\t{iterations}\t{}\t{}\t{kkt:e}\t{violation:e}\t{objective:e}\t{replay:e}\t{thrust:e}\t{turn:e}\t{wall}",
            times.subproblems, times.restorations
        )
    }
}

fn pairs(trial: usize, panel: &str, case: &str, observe: impl Fn(usize) -> Observation) {
    for reuse in [false, true] {
        let start = if reuse { "shifted" } else { "cold" };
        let mut group = [SqpGlobalization::Merit, SqpGlobalization::Funnel].map(|rule| {
            let controller = Controller::new(seeds::model(), vec![])
                .expect("valid benchmark model")
                .with_globalization(rule);
            (rule, controller)
        });

        if !(trial + usize::from(reuse)).is_multiple_of(2) {
            group.reverse();
        }

        for tick in 0..TICKS {
            let observation = observe(tick);
            let n = observation.states.len();
            let count = observation.paths.len();
            let horizon = observation.paths[0].positions.len();

            for (order, (method, controller)) in group.iter_mut().enumerate() {
                if !reuse {
                    controller.reset();
                }

                let row = observation.measure(controller, panel == "control");
                println!(
                    "{trial}\t{method:?}\t{order}\t{panel}\t{case}\t{n}\t{count}\t{horizon}\t{start}\t{tick}\t{row}"
                );
            }
            group.reverse();
        }
    }
}

pub(super) fn run() {
    let trials = std::env::var_os("JKOPT_FUNNEL_TRIALS").map_or(1, |s| {
        s.to_str()
            .and_then(|v| v.parse::<NonZeroUsize>().ok())
            .expect("JKOPT_FUNNEL_TRIALS must be a positive integer")
            .get()
    });

    println!(
        "trial\tmethod\torder\tpanel\tcase\tagents\tscenarios\thorizon\tstart\ttick\tsource\tlimit_ms\titeration_limit\ttolerance\twithin_budget\tstatus\taccepted\tsteps\tqp_calls\trestorations\tkkt\tviolation\tobjective\treplay_cost\tfirst_thrust\tfirst_turn_rate\twall_us"
    );

    for trial in 0..trials {
        for n in [1, 2, 4] {
            for count in [1, 2, 4] {
                pairs(trial, "original", "translated", |tick| {
                    Observation::new(n, count, tick)
                });
            }
        }

        pairs(trial, "tight", "separation", |tick| {
            let mut scene = Observation::new(2, 1, tick);
            let gap = 1.1 + 0.01 * tick as f64;
            scene.states[1].position[1] = gap;

            for frame in &mut scene.paths[0].positions {
                frame[0][1] = gap - 0.4;
                frame[1][1] = 0.4;
            }
            scene
        });

        pairs(trial, "tight", "disc", |tick| {
            let mut scene = Observation::new(1, 1, tick);
            scene.discs.push(Disc {
                center: [scene.states[0].position[0] + 0.5, 0.06 + 0.01 * tick as f64],
                radius: 0.16,
            });
            scene
        });

        pairs(trial, "tight", "moving_zone", |tick| {
            let mut scene = Observation::new(1, 1, tick);
            let x = scene.states[0].position[0] + 2.4 + 0.01 * tick as f64;
            let samples = (0..=scene.paths[0].positions.len())
                .map(|k| Disc {
                    center: [x - 0.2 * k as f64, 0.08],
                    radius: 0.18 + 0.08 * k as f64,
                })
                .collect();
            scene.zones.push(Zone { samples });
            scene
        });

        // Even a full turn passes within 0.42 sin(1) m of the centre.
        // The shortest first chord is 0.4875 m, past closest approach.
        pairs(trial, "control", "blocked", |tick| {
            let mut scene = Observation::new(1, 1, tick);
            scene.discs.push(Disc {
                center: [scene.states[0].position[0] + 0.42, 0.],
                radius: 0.38,
            });
            scene
        });
    }
}
