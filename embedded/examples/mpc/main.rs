//! Closed-loop translational quadrotor MPC. See embedded/README.md for the model.

mod axis;
mod noise;
mod stress;

use stress::{Controller, Experiment, Trace};

use std::time::{Duration, Instant};

use jkopt_embedded::{Inputs, Interval, Mcu, State, StaticSolver, Stop, Workspace};

const PERIOD: Duration = Duration::from_millis(5);
const DT: f32 = PERIOD.as_secs_f32();
const BLOCK: f32 = 0.2;
const MAX_ACCEL: f32 = 2.0;
const MAX_SPEED: f32 = 1.5;
const FENCE: f32 = 2.0;
const LIMIT: u32 = 256;
const TOLERANCE: f32 = 1e-4;
const FRAMES: usize = 2400;

#[derive(Clone, Copy, Default)]
struct Axis {
    position: f32,
    velocity: f32,
}

impl Axis {
    fn advance(&mut self, acceleration: f32) {
        self.position += DT * (self.velocity + 0.5 * DT * acceleration);
        self.velocity += DT * acceleration;
    }

    fn brake(self) -> f32 {
        (-self.velocity / DT).clamp(-MAX_ACCEL, MAX_ACCEL)
    }

    fn can_stop_after(mut self, acceleration: f32) -> bool {
        if acceleration.abs() > MAX_ACCEL {
            return false;
        }

        self.advance(acceleration);
        // Reserve 1 mm for rounding and the final partial braking step.
        let stop = self.position + self.velocity * self.velocity.abs() / (2.0 * MAX_ACCEL);

        self.velocity.abs() <= MAX_SPEED && self.position.abs().max(stop.abs()) <= FENCE - 0.001
    }

    fn problem(
        self,
        target: f32,
        controller: Controller,
    ) -> ([f32; axis::N], [Interval<f32>; axis::M]) {
        let mut rows = *axis::INPUTS.rows;
        let mut objective = *axis::INPUTS.objective;

        for k in 0..axis::N {
            let drift = self.position + (k + 1) as f32 * BLOCK * self.velocity;

            let (position, speed) = controller.margins(k);

            for (row, shift, margin) in [(k, drift, position), (k + axis::N, self.velocity, speed)]
            {
                rows[row].lower = rows[row].lower.map(|v| v - shift + margin);
                rows[row].upper = rows[row].upper.map(|v| v - shift - margin);
            }

            for (j, cost) in objective[..=k].iter_mut().enumerate() {
                let influence = BLOCK * BLOCK * ((k - j) as f32 + 0.5);
                *cost += 40.0 * influence * (drift - target) + 2.0 * BLOCK * self.velocity;
            }
        }

        (objective, rows)
    }
}

#[derive(Default, Debug)]
struct Flight {
    squared_error: f32,
    position_excess: f32,
    speed_excess: f32,
    thrust_excess: f32,
    tilt_excess: f32,
    misses: usize,
    fallbacks: usize,
    capped: usize,
    iterations: u32,
    peak_iterations: u32,
    max_residual: f32,
    settled: usize,
    recovery_ms: Option<usize>,
}

impl Flight {
    fn observe(&mut self, plant: [Axis; 3], target: [f32; 3], [x, y, z]: [f32; 3]) {
        for (axis, goal) in plant.into_iter().zip(target) {
            self.squared_error += (axis.position - goal).powi(2);
            self.position_excess = self.position_excess.max(axis.position.abs() - FENCE);
            self.speed_excess = self.speed_excess.max(axis.velocity.abs() - MAX_SPEED);
        }

        let lateral = x.hypot(y);
        let vertical = z + 9.81;
        self.thrust_excess = self.thrust_excess.max(lateral.hypot(vertical) - 12.2);
        self.tilt_excess = self
            .tilt_excess
            .max(lateral.atan2(vertical).to_degrees() - 20.0);
    }

    fn rms(&self) -> f32 {
        (self.squared_error / FRAMES as f32).sqrt()
    }
}

fn simulate(
    elapsed: impl FnMut(usize, Instant) -> Duration,
    times: &mut [Duration; FRAMES],
) -> Flight {
    simulate_case(elapsed, times, Controller::Nominal, Trace::default(), false)
}

fn simulate_case(
    elapsed: impl FnMut(usize, Instant) -> Duration,
    times: &mut [Duration; FRAMES],
    controller: Controller,
    trace: Trace,
    export: bool,
) -> Flight {
    simulate_route(elapsed, times, controller, trace, export, None)
}

fn simulate_route(
    mut elapsed: impl FnMut(usize, Instant) -> Duration,
    times: &mut [Duration; FRAMES],
    controller: Controller,
    trace: Trace,
    export: bool,
    mut experiment: Option<noise::Trial>,
) -> Flight {
    let mut storage = [const { (Workspace::new(), State::new()) }; 3];
    let mut solvers = storage.each_mut().map(|(scratch, state)| {
        let kernel = Mcu::<_, _, _, _, _, _, LIMIT>::new(&axis::PLAN, scratch);
        StaticSolver::new(kernel, state, TOLERANCE).expect("positive tolerance")
    });

    let mut queue = [[0.0; 3]; stress::MAX_DELAY];
    let mut plant = [Axis::default(); 3];
    let mut flight = Flight::default();

    let mut estimator = noise::Estimator::default();
    let targets = experiment
        .as_ref()
        .map_or([[1.0, -0.5, 0.75], [-0.75, 1.0, 0.25], [0.0; 3]], |trial| {
            trial.targets
        });

    for (frame, time) in times.iter_mut().enumerate() {
        let target = targets[frame / 800];
        let start = Instant::now();
        let mut measured = trace.measure(frame, plant);
        let mut goal = target;

        if controller != Controller::Nominal {
            // The route is known 100 ms ahead. Tracking and recovery are
            // always scored against the current, unshifted target.
            goal = targets[((frame + 20) / 800).min(targets.len() - 1)];

            let window = if let Some(trial) = &mut experiment {
                trial.observe(&mut measured);
                goal = trial.reference(goal);
                trial.window
            } else {
                2
            };
            estimator.update(&mut measured, window);
        }

        let mut proposed = [0.0; 3];
        let mut complete = true;

        for i in 0..3 {
            let (objective, rows) = measured[i].problem(goal[i], controller);
            let inputs = Inputs {
                objective: &objective,
                rows: &rows,
                ..axis::INPUTS
            };
            let report = solvers[i].solve(
                &inputs,
                &mut || u32::from(elapsed(frame, start) < PERIOD),
                |_, _| true,
            );
            flight.iterations += report.iterations;
            flight.peak_iterations = flight.peak_iterations.max(report.iterations);

            if export && i == 0 && !trace.missed(frame) {
                let lower = rows.map(|row| row.lower.unwrap());
                let upper = rows.map(|row| row.upper.unwrap());
                let answer = match (report.stop, solvers[i].certified()) {
                    (Stop::Converged, Some(point)) => {
                        format!(r#""x":{:?},"y":{:?}"#, point.x, point.y)
                    }
                    _ => r#""x":null,"y":null"#.to_owned(),
                };

                println!(
                    r#"{{"controller":"{controller:?}","frame":{frame},"q":{objective:?},"l":{lower:?},"u":{upper:?},"stop":"{:?}",{answer}}}"#,
                    report.stop
                );
            }

            match report.stop {
                Stop::Converged => {
                    let measures = report.residuals.expect("converged residuals");
                    flight.max_residual = flight
                        .max_residual
                        .max(measures.primal)
                        .max(measures.dual)
                        .max(measures.gap);

                    proposed[i] = solvers[i].certified().expect("converged point").x[0];
                }
                Stop::Deadline | Stop::IterationLimit => {
                    flight.capped += usize::from(report.stop == Stop::IterationLimit);
                    complete = false;
                    break;
                }
                _ => panic!("frame {frame}, axis {i}: {report:?}"),
            }
        }

        let safe = complete && (0..3).all(|i| measured[i].can_stop_after(proposed[i]));
        *time = elapsed(frame, start);
        flight.misses += usize::from(*time >= PERIOD);

        let command = if safe && *time < PERIOD {
            proposed
        } else {
            flight.fallbacks += 1;
            measured.map(Axis::brake)
        };

        let applied = if trace.delay == 0 {
            command
        } else {
            std::mem::replace(&mut queue[frame % trace.delay], command)
        };

        let mut acceleration = applied;
        acceleration[0] += trace.wind(frame);

        for (axis, acceleration) in plant.iter_mut().zip(acceleration) {
            axis.advance(acceleration);
        }

        flight.observe(plant, target, applied);
        stress::recovery(frame, plant, target, &mut flight);
    }

    flight
}

fn main() {
    match std::env::args().nth(1).as_deref() {
        Some("--noise") => return noise::sweep(),
        Some("--tune") => return noise::tune(),
        Some("--stress") => return stress::sweep(Experiment::Timed),
        Some("--ablation") => return stress::sweep(Experiment::Ablation),
        Some("--grid") => return stress::sweep(Experiment::Grid),
        Some("--export") => return stress::sweep(Experiment::Export),
        Some(arg) => panic!("unknown option {arg}"),
        None => (),
    }

    let mut times = [Duration::ZERO; FRAMES];
    let flight = simulate(|_, start| start.elapsed(), &mut times);
    let cold_ns = times[0].as_nanos();
    times.sort_unstable();
    println!(
        concat!(
            r#"{{"model":"quadrotor","hz":200,"frames":{},"cap":{},"tolerance":{},"#,
            r#""iterations":{},"peak_axis_iterations":{},"max_residual":{},"#,
            r#""cold_ns":{},"median_ns":{},"max_ns":{},"deadline_misses":{},"#,
            r#""miss_rate":{},"capped":{},"fallbacks":{},"position_rms_m":{},"#,
            r#""max_position_excess_m":{},"max_speed_excess_m_s":{},"#,
            r#""max_thrust_excess_n":{},"max_tilt_excess_deg":{}}}"#
        ),
        FRAMES,
        LIMIT,
        TOLERANCE,
        flight.iterations,
        flight.peak_iterations,
        flight.max_residual,
        cold_ns,
        times[FRAMES / 2].as_nanos(),
        times[FRAMES - 1].as_nanos(),
        flight.misses,
        flight.misses as f32 / FRAMES as f32,
        flight.capped,
        flight.fallbacks,
        flight.rms(),
        flight.position_excess,
        flight.speed_excess,
        flight.thrust_excess,
        flight.tilt_excess
    );
}

#[test]
fn tracks_waypoints_within_limits() {
    let flight = simulate(|_, _| Duration::ZERO, &mut [Duration::ZERO; FRAMES]);
    assert_eq!(flight.fallbacks, 0, "{flight:?}");
    assert!(flight.max_residual <= TOLERANCE);
    assert!(flight.rms() < 0.8, "{flight:?}");
    assert_eq!(flight.position_excess, 0.0);
    assert_eq!(flight.speed_excess, 0.0);
    assert_eq!(flight.thrust_excess, 0.0);
    assert_eq!(flight.tilt_excess, 0.0);
}

#[test]
fn expired_frames_hold_hover() {
    let flight = simulate(|_, _| PERIOD, &mut [Duration::ZERO; FRAMES]);
    assert_eq!(flight.misses, FRAMES);
    assert_eq!(flight.fallbacks, FRAMES);
    assert_eq!(flight.iterations, 0);
    assert!((flight.squared_error - 2750.0).abs() < 0.01);
}

#[test]
fn sustained_outage_brakes_in_both_directions() {
    for cutoff in [1, 150, 1000, 1700] {
        let flight = simulate(
            |frame, _| {
                if frame < cutoff {
                    Duration::ZERO
                } else {
                    PERIOD
                }
            },
            &mut [Duration::ZERO; FRAMES],
        );

        assert_eq!(flight.misses, FRAMES - cutoff);
        assert_eq!(flight.fallbacks, FRAMES - cutoff);
        assert_eq!(flight.position_excess, 0.0);
        assert_eq!(flight.speed_excess, 0.0);
        assert_eq!(flight.thrust_excess, 0.0);
        assert_eq!(flight.tilt_excess, 0.0);
    }
}

#[test]
fn rejects_commands_that_leave_too_little_braking_distance() {
    for sign in [-1.0, 1.0] {
        let mut axis = Axis {
            position: sign * 1.748,
            velocity: sign,
        };
        assert!(!axis.can_stop_after(sign * MAX_ACCEL));
        assert!(axis.can_stop_after(axis.brake()));

        for _ in 0..110 {
            axis.advance(axis.brake());
            assert!(axis.position.abs() <= FENCE);
        }

        assert!(axis.velocity.abs() < 1e-6);
    }
}

#[test]
fn resumes_tracking_after_a_dropout() {
    let flight = simulate(
        |frame, _| {
            if (120..200).contains(&frame) {
                PERIOD
            } else {
                Duration::ZERO
            }
        },
        &mut [Duration::ZERO; FRAMES],
    );

    assert_eq!(flight.misses, 80);
    assert_eq!(flight.fallbacks, flight.misses + flight.capped);
    assert!(flight.fallbacks < 120, "{flight:?}");
    assert_eq!(flight.position_excess, 0.0);
    assert_eq!(flight.speed_excess, 0.0);
    assert!(flight.rms() < 0.8);
}
