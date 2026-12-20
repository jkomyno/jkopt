//! Reproducible plant disturbances and robust prediction margins.

use super::{Axis, BLOCK, DT, FRAMES, Flight, MAX_ACCEL, PERIOD, simulate_case};
use std::time::Duration;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) enum Controller {
    #[default]
    Nominal,
    Preview,
    Robust,
}

impl Controller {
    pub(super) fn margins(self, stage: usize) -> (f32, f32) {
        if self != Self::Robust {
            return (0., 0.);
        }

        // Integrate a bounded acceleration error and the initial state box.
        // Five delayed commands can differ by up to twice the actuator limit.
        let t = (stage + 1) as f32 * BLOCK;
        // Add 0.08 m/s reserve for delayed feedback and model error.
        let velocity = 0.18 + 5.0 * DT * 2.0 * MAX_ACCEL;
        let gust = 0.35;
        (
            0.05 + velocity * t + 0.5 * gust * t * t,
            velocity + gust * t,
        )
    }
}

#[derive(Clone, Copy, Default)]
pub(super) struct Trace {
    pub gust: f32,
    pub bias: f32,
    pub delay: usize,
    pub outage: bool,
}

impl Trace {
    pub(super) fn measure(self, frame: usize, mut plant: [Axis; 3]) -> [Axis; 3] {
        if (930..1030).contains(&frame) {
            plant[0].velocity += self.bias;
        }

        plant
    }

    pub(super) fn wind(self, frame: usize) -> f32 {
        if (930..1030).contains(&frame) {
            -self.gust
        } else {
            0.0
        }
    }

    pub(super) fn missed(self, frame: usize) -> bool {
        self.outage && (970..990).contains(&frame)
    }
}

pub(super) fn recovery(frame: usize, plant: [Axis; 3], target: [f32; 3], flight: &mut Flight) {
    if !(1030..1600).contains(&frame) || flight.recovery_ms.is_some() {
        return;
    }

    let settled = plant
        .iter()
        .zip(target)
        .all(|(state, goal)| (state.position - goal).abs() <= 0.1 && state.velocity.abs() <= 0.1);

    if settled {
        flight.settled += 1;
    } else {
        flight.settled = 0;
    }

    if flight.settled == 40 {
        flight.recovery_ms = Some((frame + 1 - 1030) * PERIOD.as_millis() as usize);
    }
}

pub(super) const MAX_DELAY: usize = 80;

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Experiment {
    Timed,
    Grid,
    Ablation,
    Export,
}

const MIXED: Trace = Trace {
    gust: 0.35,
    bias: 0.1,
    delay: 5,
    outage: true,
};

pub(super) fn sweep(experiment: Experiment) {
    let export = experiment == Experiment::Export;
    let outage = Trace {
        outage: true,
        ..Trace::default()
    };

    let mut cases = vec![Trace::default(), outage, MIXED];

    match experiment {
        Experiment::Export => cases = vec![MIXED],
        Experiment::Timed => cases = cases.repeat(5),
        Experiment::Grid | Experiment::Ablation => {
            for step in 1..=16 {
                cases.push(Trace {
                    gust: step as f32 * 0.25,
                    ..outage
                });
            }

            for step in 1..=30 {
                cases.push(Trace {
                    bias: step as f32 / 20.0,
                    ..outage
                });
            }

            for delay in 1..=MAX_DELAY {
                cases.push(Trace { delay, ..outage });
            }
        }
    }

    for (index, trace) in cases.into_iter().enumerate() {
        let mut arms = if experiment == Experiment::Ablation {
            [Controller::Preview, Controller::Robust]
        } else {
            [Controller::Nominal, Controller::Robust]
        };

        if index % 2 == 1 {
            arms.reverse();
        }

        for controller in arms {
            let mut times = [Duration::ZERO; FRAMES];
            let flight = simulate_case(
                |frame, start| {
                    if trace.missed(frame) {
                        PERIOD
                    } else if experiment != Experiment::Timed {
                        Duration::ZERO
                    } else {
                        start.elapsed()
                    }
                },
                &mut times,
                controller,
                trace,
                export,
            );

            if export {
                continue;
            }

            // Injected misses have no measured solve time.
            let mut measured: Vec<_> = times
                .iter()
                .enumerate()
                .filter(|(frame, _)| !trace.missed(*frame))
                .map(|(_, time)| time.as_nanos())
                .collect();
            measured.sort_unstable();
            let measurement = |ns: u128| {
                if experiment == Experiment::Timed {
                    ns.to_string()
                } else {
                    "null".to_owned()
                }
            };

            println!(
                concat!(
                    r#"{{"case":{},"controller":"{:?}","gust":{},"bias":{},"delay_frames":{},"#,
                    r#""injected":{},"misses":{},"fallbacks":{},"capped":{},"iterations":{},"#,
                    r#""rms_m":{},"position_excess_m":{},"speed_excess_m_s":{},"#,
                    r#""thrust_excess_n":{},"tilt_excess_deg":{},"recovery_ms":{},"#,
                    r#""median_ns":{},"max_ns":{}}}"#
                ),
                if experiment == Experiment::Timed {
                    index % 3
                } else {
                    index
                },
                controller,
                trace.gust,
                trace.bias,
                trace.delay,
                if trace.outage { 20 } else { 0 },
                flight.misses,
                flight.fallbacks,
                flight.capped,
                flight.iterations,
                flight.rms(),
                flight.position_excess,
                flight.speed_excess,
                flight.thrust_excess,
                flight.tilt_excess,
                flight
                    .recovery_ms
                    .map_or("null".to_owned(), |v| v.to_string()),
                measurement(measured[measured.len() / 2]),
                measurement(*measured.last().unwrap())
            );
        }
    }
}

#[test]
fn tightening_prevents_the_combined_speed_violation() {
    let run = |controller| {
        simulate_case(
            |frame, _| {
                if MIXED.missed(frame) {
                    PERIOD
                } else {
                    Duration::ZERO
                }
            },
            &mut [Duration::ZERO; FRAMES],
            controller,
            MIXED,
            false,
        )
    };
    let nominal = run(Controller::Nominal);
    let robust = run(Controller::Robust);
    assert_eq!(nominal.misses, 20);
    assert_eq!(robust.misses, nominal.misses);
    assert!(nominal.speed_excess > 0.04);
    assert_eq!(robust.speed_excess, 0.0);
    assert_eq!(robust.position_excess, 0.0);
    assert_eq!(robust.tilt_excess, 0.0);
    assert_eq!(robust.thrust_excess, 0.0);
    assert!(robust.rms() < nominal.rms());
    assert_eq!(robust.capped, 0);
    assert!(robust.recovery_ms.is_some());
}

#[test]
fn preview_tracks_without_caps_on_clean_and_delayed_routes() {
    for trace in [
        Trace::default(),
        Trace {
            gust: -0.25,
            bias: -0.075,
            delay: 3,
            outage: true,
        },
        Trace {
            gust: 0.3,
            bias: -0.1,
            delay: 4,
            outage: true,
        },
    ] {
        let run = |controller| {
            simulate_case(
                |frame, _| {
                    if trace.missed(frame) {
                        PERIOD
                    } else {
                        Duration::ZERO
                    }
                },
                &mut [Duration::ZERO; FRAMES],
                controller,
                trace,
                false,
            )
        };
        let robust = run(Controller::Robust);
        let nominal = run(Controller::Nominal);
        assert!(robust.rms() < nominal.rms(), "{robust:?}");
        assert_eq!(robust.speed_excess, 0.);
        assert_eq!(robust.position_excess, 0.);
        if !trace.outage {
            assert_eq!(robust.capped, 0);
        }
    }
}
