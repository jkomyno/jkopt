use jkopt::trajectory::Dual;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3};

use crate::Error;

/// A point mass. Heading increases from +x toward +y. Pitch is positive upward.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct State {
    /// Cartesian position with altitude last.
    pub position: [f64; 3],
    /// Forward speed in metres per second.
    pub speed: f64,
    /// Azimuth in radians, modulo a full turn.
    pub heading: f64,
    /// Elevation in radians.
    pub pitch: f64,
}

/// Command held over a sample interval.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Input {
    /// Forward acceleration before drag.
    pub thrust: f64,
    /// Heading change per second.
    pub turn_rate: f64,
    /// Pitch change per second.
    pub pitch_rate: f64,
}

/// Limits and weights shared by all agents.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Model {
    /// Positive sample interval.
    pub dt: f64,
    /// Quadratic drag coefficient in inverse metres.
    pub drag: f64,
    /// Maximum nonnegative thrust per unit mass.
    pub max_thrust: f64,
    /// Maximum absolute heading rate.
    pub max_turn: f64,
    /// Maximum absolute pitch rate.
    pub max_pitch_rate: f64,
    /// Maximum absolute pitch, strictly less than a right angle.
    pub max_pitch: f64,
    /// Maximum nonnegative speed.
    pub max_speed: f64,
    /// Minimum pairwise distance throughout every chord.
    pub separation: f64,
    /// Weight on squared commands, outside the maximum over forecasts.
    pub effort: f64,
}

impl Default for Model {
    fn default() -> Self {
        Self {
            dt: 1.,
            drag: 0.,
            max_thrust: 2.,
            max_turn: 1.,
            max_pitch_rate: 1.,
            max_pitch: FRAC_PI_3,
            max_speed: 10.,
            separation: 1.,
            effort: 0.1,
        }
    }
}

impl State {
    pub(crate) fn components(self) -> [f64; 6] {
        let [x, y, z] = self.position;
        [x, y, z, self.speed, self.heading, self.pitch]
    }

    pub(crate) fn valid(self, model: Model) -> bool {
        self.position.iter().all(|v| v.is_finite())
            && self.heading.is_finite()
            && self.pitch.abs() <= model.max_pitch
            && (0. ..=model.max_speed).contains(&self.speed)
    }
}

pub(crate) fn difference(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}

pub(crate) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

impl Model {
    pub(crate) fn validate(self) -> Result<(), Error> {
        if self.dt <= 0.
            || self.max_pitch >= FRAC_PI_2
            || !self.separation.powi(2).is_finite()
            || [
                self.dt,
                self.drag,
                self.max_thrust,
                self.max_turn,
                self.max_pitch_rate,
                self.max_pitch,
                self.max_speed,
                self.separation,
                self.effort,
            ]
            .iter()
            .any(|&v| !v.is_finite() || v < 0.)
        {
            return Err(Error::Invalid("model"));
        }
        Ok(())
    }

    pub(crate) fn propagate(
        self,
        [x, y, z, v, heading, pitch]: [Dual; 6],
        [thrust, turn, climb]: [Dual; 3],
    ) -> [Dual; 6] {
        let speed = v + self.dt * (thrust - self.drag * v.square());
        let heading = heading + self.dt * turn;
        let pitch = pitch + self.dt * climb;
        let (sy, cy) = heading.sin_cos();
        let (sp, cp) = pitch.sin_cos();
        let distance = self.dt * speed;
        [
            x + distance * cp * cy,
            y + distance * cp * sy,
            z + distance * sp,
            speed,
            heading,
            pitch,
        ]
    }

    /// Take one semi-implicit step without clipping or checking limits.
    #[must_use]
    pub fn advance(&self, state: State, input: Input) -> State {
        let control = [input.thrust, input.turn_rate, input.pitch_rate];
        let [x, y, z, speed, heading, pitch] = self
            .propagate(state.components().map(Dual::from), control.map(Dual::from))
            .map(|v| v.value);
        State {
            position: [x, y, z],
            speed,
            heading,
            pitch,
        }
    }

    /// Recover speed and direction from two successive positions. A stationary
    /// sample cannot reveal rotation and retains the preceding angles.
    /// A moving sample just outside the speed or pitch limit is snapped
    /// to the limit only if that motion reproduces the observed position
    /// to roundoff. Other out-of-range estimates remain visible to callers.
    ///
    /// # Errors
    ///
    /// Rejects invalid intervals, nonfinite results and purely vertical motion,
    /// which has no observable azimuth and lies outside the pitch envelope.
    pub fn estimate(&self, previous: State, position: [f64; 3]) -> Result<State, Error> {
        let [dx, dy, dz] = difference(position, previous.position);
        let horizontal = dx.hypot(dy);
        let speed = horizontal.hypot(dz) / self.dt;

        let (heading, pitch) = if horizontal > 0. {
            (dy.atan2(dx), dz.atan2(horizontal))
        } else if dz == 0. {
            (previous.heading, previous.pitch)
        } else {
            return Err(Error::Invalid("vertical measurement"));
        };

        if !self.dt.is_finite()
            || self.dt <= 0.
            || !speed.is_finite()
            || !heading.is_finite()
            || !pitch.is_finite()
        {
            return Err(Error::Invalid("measurement"));
        }

        let measured = State {
            position,
            speed,
            heading,
            pitch,
        };

        if speed == 0.
            || measured.valid(*self)
            || self.max_speed < 0.
            || !(0. ..FRAC_PI_2).contains(&self.max_pitch)
        {
            return Ok(measured);
        }

        let bounded = State {
            speed: speed.min(self.max_speed),
            pitch: pitch.clamp(-self.max_pitch, self.max_pitch),
            ..measured
        };

        // Estimates describe the velocity after acceleration and drag.
        let coast = Self { drag: 0., ..*self };
        let projected = coast.advance(
            State {
                position: previous.position,
                ..bounded
            },
            Input::default(),
        );

        let error = 8. * f64::EPSILON * (self.dt * bounded.speed);

        if error.is_finite()
            && difference(projected.position, position)
                .into_iter()
                .all(|d| d.abs() <= error)
        {
            Ok(bounded)
        } else {
            Ok(measured)
        }
    }
}
