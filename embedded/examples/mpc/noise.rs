//! Position-only tracking with identical noise streams and 100 ms preview.

use super::{Axis, Controller, DT, FRAMES, Trace, simulate_route};
use std::time::Duration;

#[derive(Default)]
pub(super) struct Estimator {
    history: [[f32; 3]; 9],
    count: usize,
}

impl Estimator {
    pub(super) fn update(&mut self, measured: &mut [Axis; 3], window: usize) {
        self.history.rotate_right(1);
        self.history[0] = measured.map(|axis| axis.position);
        self.count = (self.count + 1).min(window);
        let samples = &self.history[..self.count];

        for (axis, state) in measured.iter_mut().enumerate() {
            if self.count <= 2 {
                state.velocity = if self.count == 1 {
                    0.0
                } else {
                    (state.position - samples[1][axis]) / DT
                };
                continue;
            }

            // Fit p(t) = p_now + v*t on the trailing window. Centering
            // the sample times makes the normal equations diagonal.
            let n = self.count as f32;
            let center = (n - 1.) * 0.5;
            let mean = samples.iter().map(|p| p[axis]).sum::<f32>() / n;
            let moment = samples
                .iter()
                .enumerate()
                .map(|(i, p)| (center - i as f32) * (p[axis] - mean))
                .sum::<f32>();

            let slope = moment * 12. / (n * (n * n - 1.));
            state.position = mean + center * slope;
            state.velocity = slope / DT;
        }
    }
}

pub(super) struct Trial {
    pub targets: [[f32; 3]; 3],
    pub window: usize,
    state: u64,
    amplitude: f32,
}

fn sample(state: &mut u64) -> f32 {
    *state = state
        .wrapping_mul(6364136223846793005)
        .wrapping_add(1442695040888963407);
    (*state >> 40) as f32 / 8388608. - 1.
}

impl Trial {
    fn new(mut state: u64, window: usize, amplitude: f32) -> Self {
        let targets = std::array::from_fn(|_| std::array::from_fn(|_| sample(&mut state)));
        Self {
            targets,
            window,
            state,
            amplitude,
        }
    }

    pub(super) fn observe(&mut self, axes: &mut [Axis; 3]) {
        for axis in axes {
            axis.position += self.amplitude * sample(&mut self.state);
        }
    }
}

pub(super) fn sweep() {
    println!(
        "seed\tnoise_m\tgust\twindow\trms_m\tspeed_excess\tposition_excess\tthrust_excess\ttilt_excess\tfallbacks\tcapped\tmisses\tp99_us\tmax_us"
    );
    for seed in 8121..=8128 {
        for amplitude in [0., 0.001, 0.003] {
            for gust in [0., 0.35, 3.] {
                for window in if seed % 2 == 0 { [2, 9] } else { [9, 2] } {
                    let mut times = [Duration::ZERO; FRAMES];
                    let flight = simulate_route(
                        |_, start| start.elapsed(),
                        &mut times,
                        Controller::Robust,
                        Trace {
                            gust,
                            ..Trace::default()
                        },
                        false,
                        Some(Trial::new(seed, window, amplitude)),
                    );
                    times.sort_unstable();
                    println!(
                        "{seed}\t{amplitude}\t{gust}\t{window}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        flight.rms(),
                        flight.speed_excess,
                        flight.position_excess,
                        flight.thrust_excess,
                        flight.tilt_excess,
                        flight.fallbacks,
                        flight.capped,
                        flight.misses,
                        times[FRAMES * 99 / 100].as_micros(),
                        times[FRAMES - 1].as_micros()
                    );
                }
            }
        }
    }
}

#[test]
fn fits_constant_velocity_from_positions_alone() {
    for window in [2, 9] {
        let mut estimator = Estimator::default();
        for i in 0..20 {
            let position = 0.3 - DT * 0.7 * i as f32;
            let mut measured = [Axis {
                position,
                velocity: f32::NAN,
            }; 3];
            estimator.update(&mut measured, window);
            let expected = if i == 0 { 0. } else { -0.7 };
            for state in measured {
                assert!((state.position - position).abs() < 1e-6);
                assert!((state.velocity - expected).abs() < 1e-5);
            }
        }
    }
}
