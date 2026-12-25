//! Open-loop forecasts and a reactive pursuer for closed-loop simulations.
//!
//! ```
//! use jkopt_flight::motion::{Body, Motion};
//! let body = Body { position: [0.; 3], velocity: [2., 0., 1.] };
//! let path = body.predict(Motion::Velocity, 2, 0.5)?;
//! assert_eq!(path, [[1., 0., 0.5], [2., 0., 1.]]);
//! # Ok::<(), jkopt_flight::Error>(())
//! ```

use crate::model::{difference, dot};
use crate::{Error, Pursuer, Scenario};

const MAX_POSITIONS: usize = 262_144;
const MAX_HYPOTHESES: usize = 256;

/// Cartesian motion at the start of an interval.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Body {
    /// Position in metres.
    pub position: [f64; 3],
    /// Velocity in metres per second.
    pub velocity: [f64; 3],
}

/// Prescribed motion, independent of other bodies.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Motion {
    /// Keep the initial velocity.
    Velocity,
    /// Constant Cartesian acceleration in metres per second squared.
    Acceleration([f64; 3]),
    /// Rotate horizontal velocity while preserving vertical velocity.
    Turn {
        /// Signed radians per second about the vertical axis.
        rate: f64,
    },
    /// Travel straight until a coordinated turn begins.
    Maneuver {
        /// Zero-based index of the first turning interval.
        onset: usize,
        /// Signed radians per second about the vertical axis.
        rate: f64,
    },
}

impl Body {
    fn valid(self) -> bool {
        self.position
            .into_iter()
            .chain(self.velocity)
            .all(f64::is_finite)
    }

    /// Integrate one interval of duration `dt` seconds, starting at interval zero.
    ///
    /// # Errors
    ///
    /// Rejects nonpositive intervals, nonfinite inputs and nonfinite predictions.
    pub fn advance(self, motion: Motion, step: usize, dt: f64) -> Result<Self, Error> {
        if dt <= 0. || !dt.is_finite() || !self.valid() {
            return Err(Error::Invalid("motion"));
        }

        let v = self.velocity;
        let (mean, velocity) = match motion {
            Motion::Velocity => (v, v),
            Motion::Acceleration(a) => (
                std::array::from_fn(|i| v[i] + 0.5 * dt * a[i]),
                std::array::from_fn(|i| v[i] + dt * a[i]),
            ),
            Motion::Maneuver { onset, rate } if step < onset && rate.is_finite() => (v, v),
            Motion::Turn { rate } | Motion::Maneuver { rate, .. } => {
                let angle = dt * rate;
                let half = 0.5 * angle;
                let rotate = |theta: f64, scale: f64| {
                    let (s, c) = theta.sin_cos();
                    [
                        scale * (c * v[0] - s * v[1]),
                        scale * (s * v[0] + c * v[1]),
                        v[2],
                    ]
                };

                // The chord uses the midpoint direction. Its length stays well
                // conditioned as the turn rate tends to zero.
                let sinc = if half == 0. { 1. } else { half.sin() / half };
                (rotate(half, sinc), rotate(angle, 1.))
            }
        };

        let position = std::array::from_fn(|i| self.position[i] + dt * mean[i]);
        let next = Self { position, velocity };

        if !next.valid() {
            return Err(Error::Invalid("prediction"));
        }

        Ok(next)
    }

    /// Predict one position per interval. The first is one sample ahead.
    ///
    /// # Errors
    ///
    /// Rejects horizons outside 1 to 262,144 and any error from [`Self::advance`].
    pub fn predict(self, motion: Motion, horizon: usize, dt: f64) -> Result<Vec<[f64; 3]>, Error> {
        if !(1..=MAX_POSITIONS).contains(&horizon) {
            return Err(Error::Invalid("prediction horizon"));
        }

        let mut body = self;
        let mut positions = Vec::new();

        for step in 0..horizon {
            body = body.advance(motion, step, dt)?;
            positions.push(body.position);
        }
        Ok(positions)
    }
}

/// Proportional navigation based on the observed line of sight.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Guidance {
    /// Nonnegative, dimensionless navigation constant.
    pub gain: f64,
    /// Magnitude limit in metres per second squared.
    pub max_acceleration: f64,
}

fn norm([x, y, z]: [f64; 3]) -> f64 {
    x.hypot(y).hypot(z)
}

impl Guidance {
    /// Apply gain times closing speed times the derivative of the sight unit
    /// vector. Hold that acceleration for one interval. A coincident or
    /// receding target gives zero acceleration.
    ///
    /// # Errors
    ///
    /// Rejects invalid bodies, limits, intervals or nonfinite relative motion.
    pub fn advance(self, pursuer: Body, target: Body, dt: f64) -> Result<Body, Error> {
        if !pursuer.valid()
            || !target.valid()
            || !self.gain.is_finite()
            || self.gain < 0.
            || !self.max_acceleration.is_finite()
            || self.max_acceleration < 0.
        {
            return Err(Error::Invalid("guidance"));
        }
        let offset = difference(target.position, pursuer.position);
        let range = norm(offset);

        if range == 0. {
            return pursuer.advance(Motion::Velocity, 0, dt);
        }

        let sight = offset.map(|v| v / range);
        let relative = difference(target.velocity, pursuer.velocity);
        let closing = -dot(sight, relative);
        let transverse = std::array::from_fn(|i| relative[i] + closing * sight[i]);
        let speed = norm(transverse);

        if !range.is_finite() || !closing.is_finite() || !speed.is_finite() {
            return Err(Error::Invalid("relative motion"));
        }
        if closing <= 0. || speed == 0. || self.gain == 0. {
            return pursuer.advance(Motion::Velocity, 0, dt);
        }

        let requested = self.gain * closing * (speed / range);

        if !requested.is_finite() {
            return Err(Error::Invalid("guidance acceleration"));
        }

        let magnitude = requested.min(self.max_acceleration);
        let acceleration = transverse.map(|v| magnitude * (v / speed));

        pursuer.advance(Motion::Acceleration(acceleration), 0, dt)
    }
}

/// Joint forecasts for the same maneuver draw. Pursuers follow exogenous
/// hypotheses here. Use [`Guidance::advance`] to react to actual observations.
#[derive(Clone, Debug, PartialEq)]
pub struct Forecast {
    /// Reference trajectories in controller input order.
    pub roles: Scenario,
    /// Pursuer positions indexed by interval, then pursuer.
    pub pursuers: Vec<Vec<[f64; 3]>>,
    /// Original zero-based draw indices producing this identical joint forecast.
    pub labels: Vec<usize>,
}

impl Forecast {
    /// Combine the observed pursuers and this draw's future centres for
    /// [`crate::Controller::step_avoiding`]. Keep the same pursuer order.
    ///
    /// # Errors
    ///
    /// Rejects inconsistent frame sizes, invalid centres and nonpositive
    /// or unrepresentable squared radii.
    pub fn tracks(&self, observed: &[Body], radius: f64) -> Result<Vec<Pursuer>, Error> {
        let horizon = self.roles.positions.len();

        if horizon == 0
            || !Pursuer::valid_radius(radius)
            || self.pursuers.len() != horizon
            || self
                .pursuers
                .iter()
                .any(|frame| frame.len() != observed.len())
        {
            return Err(Error::Invalid("pursuer forecast"));
        }

        observed
            .iter()
            .enumerate()
            .map(|(i, body)| {
                let track = Pursuer {
                    positions: std::iter::once(body.position)
                        .chain(self.pursuers.iter().map(|frame| frame[i]))
                        .collect(),
                    radius,
                };
                track
                    .valid(horizon)
                    .then_some(track)
                    .ok_or(Error::Invalid("pursuer"))
            })
            .collect()
    }
}

/// Parameters of a reproducible set of maneuver hypotheses.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sampler {
    /// Initial state of the local random stream.
    pub seed: u64,
    /// Number of joint draws before combining duplicates.
    pub hypotheses: usize,
    /// Positive number of forecast intervals.
    pub horizon: usize,
    /// Sample interval in seconds.
    pub dt: f64,
    /// Maximum absolute turn rate in radians per second.
    pub max_rate: f64,
    /// Maximum fractional speed change between zero and one.
    pub speed_spread: f64,
}

impl Sampler {
    /// Draw a speed factor, turn rate and onset independently for each body.
    /// Factors and rates are uniform about one and zero respectively. Onsets
    /// range from the first to the last forecast interval.
    ///
    /// # Errors
    ///
    /// Rejects missing references, invalid motion or sampling parameters, more
    /// than 256 draws or more than 262,144 predicted positions before merging.
    pub fn generate(self, references: &[Body], pursuers: &[Body]) -> Result<Vec<Forecast>, Error> {
        let count = references
            .len()
            .checked_add(pursuers.len())
            .and_then(|n| n.checked_mul(self.horizon))
            .and_then(|n| n.checked_mul(self.hypotheses));

        if references.is_empty()
            || count.is_none_or(|n| !(1..=MAX_POSITIONS).contains(&n))
            || self.hypotheses > MAX_HYPOTHESES
            || self.dt <= 0.
            || self.max_rate < 0.
            || !(self.dt * self.max_rate).is_finite()
            || !(0. ..=1.).contains(&self.speed_spread)
            || !references.iter().chain(pursuers).all(|body| body.valid())
        {
            return Err(Error::Invalid("forecast parameters"));
        }

        let mut state = self.seed;
        let mut draw = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 11) as f64 / (1_u64 << 53) as f64
        };

        let mut sample = |bodies: &[Body]| -> Result<Vec<Vec<[f64; 3]>>, Error> {
            let mut frames: Vec<_> = (0..self.horizon)
                .map(|_| Vec::with_capacity(bodies.len()))
                .collect();

            for mut body in bodies.iter().copied() {
                let scale = 1. + self.speed_spread * (2. * draw() - 1.);
                body.velocity = body.velocity.map(|v| scale * v);
                let motion = Motion::Maneuver {
                    onset: (draw() * self.horizon as f64) as usize,
                    rate: self.max_rate * (2. * draw() - 1.),
                };

                for (step, frame) in frames.iter_mut().enumerate() {
                    body = body.advance(motion, step, self.dt)?;
                    frame.push(body.position);
                }
            }

            Ok(frames)
        };

        let mut forecasts: Vec<Forecast> = Vec::new();

        for label in 0..self.hypotheses {
            let roles = Scenario {
                positions: sample(references)?,
            };

            let paths = sample(pursuers)?;

            if let Some(first) = forecasts
                .iter_mut()
                .find(|f| f.roles == roles && f.pursuers == paths)
            {
                first.labels.push(label);
            } else {
                forecasts.push(Forecast {
                    roles,
                    pursuers: paths,
                    labels: vec![label],
                });
            }
        }

        Ok(forecasts)
    }
}
