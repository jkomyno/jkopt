//! Replan with exogenous forecasts, then check the movement of reactive pursuers.

use std::time::Duration;

use jkopt::SqpSettings;
use jkopt_flight::motion::{Body, Guidance, Motion, Sampler};
use jkopt_flight::{Controller, Error, Model, State};

fn miss_distance(a: State, b: State, p: [f64; 3], q: [f64; 3]) -> f64 {
    let start: [f64; 3] = std::array::from_fn(|i| a.position[i] - p[i]);
    let delta: [f64; 3] = std::array::from_fn(|i| b.position[i] - q[i] - start[i]);
    let dot = |x: [f64; 3]| x.iter().zip(delta).map(|(x, d)| x * d).sum::<f64>();
    let speed2 = dot(delta);
    let t = if speed2 == 0. {
        0.
    } else {
        (-dot(start) / speed2).clamp(0., 1.)
    };

    let [x, y, z] = std::array::from_fn(|i| start[i] + t * delta[i]);

    x.hypot(y).hypot(z)
}

#[test]
fn two_agents_track_and_two_hold_amid_reactive_pursuit() -> Result<(), Error> {
    let model = Model {
        dt: 0.4,
        drag: 0.1,
        ..Model::default()
    };
    let mut controller = Controller::new(model, vec![])?;
    let mut agents = [(0., 0.7), (4., 0.), (8., 0.), (12., 0.7)].map(|(y, speed)| State {
        position: [0., y, 0.],
        speed,
        ..State::default()
    });

    let initial = agents;
    let mut roles = [12., 0.].map(|y| Body {
        position: [0.2, y, 0.],
        velocity: [0.8, 0., 0.08],
    });

    let mut pursuers = [0.6, 11.4].map(|y| Body {
        position: [-5.2, y, 0.],
        velocity: [0.95, 0., 0.],
    });

    let guidance = Guidance {
        gain: 3.,
        max_acceleration: 0.4,
    };

    let settings = SqpSettings {
        tolerance: 1e-5,
        iteration_limit: 80,
        time_limit: Some(Duration::from_secs(2)),
        ..SqpSettings::default()
    };

    let radius = 1.;
    let mut closest = f64::INFINITY;

    for tick in 0..50 {
        let forecasts = Sampler {
            seed: 42 + tick as u64,
            hypotheses: 2,
            horizon: 2,
            dt: model.dt,
            max_rate: 0.06,
            speed_spread: 0.015,
        }
        .generate(&roles, &pursuers)?;

        let mut paths = Vec::new();
        let mut tracks = Vec::new();

        for forecast in forecasts {
            tracks.extend(forecast.tracks(&pursuers, radius)?);
            paths.push(forecast.roles);
        }

        assert_eq!(tracks.len(), 4);
        let plan = controller
            .step_avoiding(&agents, &paths, &[], &tracks, settings.clone())
            .unwrap_or_else(|e| {
                panic!(
                    "tick {tick} failed with {e:?} and {:?}",
                    controller.last_report()
                )
            });

        assert_eq!(plan.roles, [Some(1), None, None, Some(0)]);
        assert_eq!(plan.warm_started, tick > 0);
        assert_eq!(plan.steps.len(), 2);
        assert!(controller.last_report().unwrap().violation <= settings.tolerance);

        let mut start = agents.as_slice();

        for (k, step) in plan.steps.iter().enumerate() {
            assert_eq!(controller.replay(start, &step.inputs, &[])?, step.states);

            for track in &tracks {
                for (&a, &b) in start.iter().zip(&step.states) {
                    let miss = miss_distance(a, b, track.positions[k], track.positions[k + 1]);
                    assert!(miss >= radius, "tick {tick} step {k} forecast miss {miss}");
                }
            }

            start = &step.states;
        }

        let first = &plan.steps[0];

        for (pursuer, i) in pursuers.iter_mut().zip([0, 3]) {
            let s = agents[i];
            let (sy, cy) = s.heading.sin_cos();
            let (sp, cp) = s.pitch.sin_cos();
            let observed = Body {
                position: s.position,
                velocity: [s.speed * cp * cy, s.speed * cp * sy, s.speed * sp],
            };
            let next = guidance.advance(*pursuer, observed, model.dt)?;

            for (&a, &b) in agents.iter().zip(&first.states) {
                let miss = miss_distance(a, b, pursuer.position, next.position);
                assert!(miss >= radius, "tick {tick} actual miss {miss}");
                closest = closest.min(miss);
            }

            *pursuer = next;
        }

        for (agent, state) in agents.iter_mut().zip(&first.states) {
            *agent = model.estimate(*agent, state.position)?;
        }

        for i in [1, 2] {
            let [x, y, z] = std::array::from_fn(|j| agents[i].position[j] - initial[i].position[j]);
            assert!(
                x.hypot(y).hypot(z) < 1e-3,
                "idle agent {i} drifted at tick {tick}"
            );
        }

        let rate = if tick / 12 % 2 == 0 { 0.04 } else { -0.04 };

        for role in &mut roles {
            *role = role.advance(Motion::Turn { rate }, tick, model.dt)?;
        }
    }

    assert!(closest < 4., "closest approach {closest}");

    for i in [0, 3] {
        assert!(agents[i].position[0] > 12. && agents[i].position[2] > 1.);
    }

    Ok(())
}
