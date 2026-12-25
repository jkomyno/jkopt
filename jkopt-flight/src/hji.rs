//! Planar two-player feedback on a finite-horizon Hamilton-Jacobi-Isaacs grid.
//!
//! The evader maximizes the closest separation and the pursuer minimizes it.
//! One step turns each heading and then follows a straight chord at fixed speed.
//! The value is signed clearance in metres. See the crate guide for error bounds.
//!
//! ```
//! use jkopt_flight::hji::{Game, Mesh, Player, State, Verdict};
//! let game = Game {
//!     evader: Player { speed: 1., max_turn: 1. },
//!     pursuer: Player { speed: 1.5, max_turn: 2. },
//!     radius: 1., dt: 0.2,
//! };
//! let grid = game.solve(Mesh {
//!     steps: 2, spacing: 0.1, cells: 40, bearings: 8, turn_samples: 1,
//! })?;
//! let state = State { offset: [3., 0.], evader: 0., pursuer: 0. };
//! let first = grid.feedback(state, 2)?;
//! assert_eq!(first.value.verdict(), Verdict::Escape);
//! assert!(first.closest > game.radius);
//! # Ok::<(), jkopt_flight::Error>(())
//! ```

mod interpolation;

use crate::{Disc, Error, Zone};
use std::f64::consts::{PI, TAU};

/// A player moves at a fixed speed and can change heading in either direction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Player {
    /// Nonnegative forward speed in metres per second.
    pub speed: f64,
    /// Maximum absolute turn rate in radians per second.
    pub max_turn: f64,
}

/// Relative observation in a common Cartesian frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct State {
    /// Position of evader minus position of pursuer, in metres.
    pub offset: [f64; 2],
    /// Evader heading in radians from the positive x axis.
    pub evader: f64,
    /// Pursuer heading in the same frame.
    pub pursuer: f64,
}

/// The target includes contact at the exact capture radius.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Game {
    /// Player maximizing minimum clearance.
    pub evader: Player,
    /// Player minimizing minimum clearance.
    pub pursuer: Player,
    /// Nonnegative capture radius in metres.
    pub radius: f64,
    /// Positive duration of each control interval in seconds.
    pub dt: f64,
}

/// Polar discretization. The radial domain must cover every possible capture.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mesh {
    /// Number of feedback intervals.
    pub steps: usize,
    /// Distance between radial samples, in metres.
    pub spacing: f64,
    /// Radial intervals from zero. The outer radius is `cells * spacing`.
    pub cells: usize,
    /// Periodic samples for each player's heading relative to the line of sight.
    pub bearings: usize,
    /// Positive turn increments per direction, including the extreme turn.
    /// A player able to reverse in one interval samples twice this many headings.
    pub turn_samples: usize,
}

/// Bounds on the signed closest approach for the sampled-time game.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Value {
    /// Nominal semi-Lagrangian estimate.
    pub estimate: f64,
    /// Lower bound after allowing for unsampled pursuer turns and interpolation.
    pub lower: f64,
    /// Upper bound after allowing for unsampled evader turns and interpolation.
    pub upper: f64,
}

/// Interpretation of the bounds. Floating-point arithmetic is unaudited.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    /// The lower bound is strictly positive.
    Escape,
    /// The upper bound is nonpositive.
    Capture,
    /// The bounds straddle the capture threshold.
    Unresolved,
}

impl Value {
    /// Classify only when both sides of the interval agree.
    #[must_use]
    pub fn verdict(self) -> Verdict {
        if self.lower > 0. {
            Verdict::Escape
        } else if self.upper <= 0. {
            Verdict::Capture
        } else {
            Verdict::Unresolved
        }
    }

    fn exact(value: f64) -> Self {
        Self {
            estimate: value,
            lower: value,
            upper: value,
        }
    }

    fn combine(self, other: Self, f: fn(f64, f64) -> f64) -> Self {
        Self {
            estimate: f(self.estimate, other.estimate),
            lower: f(self.lower, other.lower),
            upper: f(self.upper, other.upper),
        }
    }
}

/// One nominal maximizing move and minimizing reply at the observed state.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Feedback {
    /// Bounds on the game value before the move. The selected rates optimize
    /// the nominal estimate only, so the bounds do not certify these commands.
    pub value: Value,
    /// Signed commanded heading rates in evader, pursuer order.
    pub rates: [f64; 2],
    /// State after the pair of commands.
    pub next: State,
    /// Closest separation along the relative chord, in metres.
    pub closest: f64,
}

/// Values indexed by remaining intervals, range and two relative bearings.
#[derive(Debug)]
pub struct Grid {
    game: Game,
    mesh: Mesh,
    width: [usize; 2],
    layers: Vec<Vec<Value>>,
}

#[derive(Clone, Copy)]
struct Move {
    angle: f64,
    rate: f64,
    delta: [f64; 2],
}

fn wrap(angle: f64) -> f64 {
    // Reducing a large heading modulo the rounded value of 2π can lose entire turns.
    let (sin, cos) = angle.sin_cos();
    sin.atan2(cos)
}

impl Game {
    fn span(self, player: Player) -> f64 {
        (player.max_turn * self.dt).min(PI)
    }

    fn travel(self, steps: usize) -> f64 {
        (self.evader.speed + self.pursuer.speed) * self.dt * steps as f64
    }

    /// Compute all finite-horizon layers, with layer zero equal to current clearance.
    ///
    /// # Errors
    ///
    /// Rejects invalid or nonfinite parameters, an insufficient radial domain,
    /// and meshes requiring over two million stored values or fifty million
    /// control pairs across the computed layers.
    pub fn solve(self, mesh: Mesh) -> Result<Grid, Error> {
        let players = [self.evader, self.pursuer];
        let outer = mesh.spacing * mesh.cells as f64;

        if self.dt <= 0.
            || !(self.dt * mesh.steps as f64).is_finite()
            || self.radius < 0.
            || players
                .iter()
                .any(|p| p.speed < 0. || p.max_turn < 0. || !(p.max_turn * self.dt).is_finite())
            || mesh.steps == 0
            || mesh.cells == 0
            || mesh.bearings < 2
            || mesh.turn_samples == 0
            || mesh.spacing <= 0.
            || !(outer + self.radius + self.travel(mesh.steps)).is_finite()
            || outer <= self.radius + self.travel(mesh.steps)
        {
            return Err(Error::Invalid("feedback grid"));
        }

        let width = players.map(|p| if self.span(p) >= PI { 1 } else { mesh.bearings });
        let large = Error::Invalid("feedback grid work");
        let layer = mesh
            .cells
            .checked_add(1)
            .and_then(|n| n.checked_mul(width[0]))
            .and_then(|n| n.checked_mul(width[1]))
            .ok_or_else(|| large.clone())?;

        let controls = mesh
            .turn_samples
            .checked_mul(2)
            .and_then(|n| n.checked_add(1))
            .ok_or_else(|| large.clone())?;

        if mesh
            .steps
            .checked_add(1)
            .and_then(|n| n.checked_mul(layer))
            .is_none_or(|n| n > 2_000_000)
            || [mesh.steps, controls, controls]
                .into_iter()
                .try_fold(layer, usize::checked_mul)
                .is_none_or(|n| n > 50_000_000)
        {
            return Err(large);
        }

        let mut grid = Grid {
            game: self,
            mesh,
            width,
            layers: Vec::with_capacity(mesh.steps + 1),
        };

        let menus = |p, n| {
            (0..n)
                .map(|i| grid.moves(p, TAU * i as f64 / n as f64))
                .collect::<Vec<_>>()
        };
        let evader = menus(self.evader, width[0]);
        let pursuer = menus(self.pursuer, width[1]);

        for t in 0..=mesh.steps {
            let mut values = Vec::with_capacity(layer);

            for i in 0..=mesh.cells {
                let r = i as f64 * mesh.spacing;

                for e in &evader {
                    for p in &pursuer {
                        let value = if t == 0 {
                            Value::exact(r - self.radius)
                        } else {
                            grid.backup(r, e, p, t).0
                        };

                        if ![value.lower, value.estimate, value.upper]
                            .iter()
                            .all(|v| v.is_finite())
                        {
                            return Err(Error::Invalid("feedback arithmetic"));
                        }
                        values.push(value);
                    }
                }
            }

            grid.layers.push(values);
        }

        Ok(grid)
    }
}

impl Grid {
    /// Parameters used to compute this grid.
    #[must_use]
    pub fn game(&self) -> Game {
        self.game
    }

    /// Mesh used to compute this grid.
    #[must_use]
    pub fn mesh(&self) -> Mesh {
        self.mesh
    }

    /// Cover every heading pair with one disc at each supplied centre.
    ///
    /// Start with the observed centre and supply one prediction per game
    /// interval. The requested horizon counts down to zero at the last
    /// centre. Positive padding in metres keeps tangency to the exported
    /// disc outside the contact set. Only the sampled discs inherit the
    /// assumptions of [`Self::cover_radius`]. Between samples the flight
    /// controller checks the specified linear interpolation.
    ///
    /// ```
    /// use jkopt_flight::hji::{Game, Mesh, Player};
    /// let player = Player { speed: 1., max_turn: 1. };
    /// let game = Game { evader: player, pursuer: player, radius: 0.5, dt: 0.1 };
    /// let grid = game.solve(Mesh {
    ///     steps: 2, spacing: 0.1, cells: 20, bearings: 8, turn_samples: 1,
    /// })?;
    /// let zone = grid.capture_zone(&[[0., 0.], [0.1, 0.]], 0.02)?;
    /// assert_eq!(zone.samples[1].radius, 0.52);
    /// # Ok::<(), jkopt_flight::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires one or more intervals within this grid, finite centres
    /// and a buffer that strictly increases every representable radius.
    pub fn capture_zone(&self, centers: &[[f64; 2]], padding: f64) -> Result<Zone, Error> {
        let horizon = centers.len().saturating_sub(1);

        if horizon == 0 || horizon > self.mesh.steps || !padding.is_finite() || padding <= 0. {
            return Err(Error::Invalid("capture zone"));
        }

        let mut samples = Vec::with_capacity(centers.len());

        for (stage, &center) in centers.iter().enumerate() {
            let cover = self.cover_radius(horizon - stage)?;
            let radius = cover + padding;

            if radius <= cover {
                return Err(Error::Invalid("capture padding"));
            }
            samples.push(Disc { center, radius });
        }
        let zone = Zone { samples };
        zone.validate(horizon)?;

        Ok(zone)
    }

    fn moves(&self, player: Player, heading: f64) -> Vec<Move> {
        let m = self.mesh.turn_samples;
        let span = self.game.span(player);
        let full = span >= PI;
        let count = if span == 0. {
            1
        } else {
            2 * m + usize::from(!full)
        };

        (0..count)
            .map(|i| {
                let fraction = i as f64 / m as f64;
                let (angle, rate) = if full {
                    let angle = PI * fraction;
                    let rate = (wrap(angle - heading) / self.game.dt)
                        .clamp(-player.max_turn, player.max_turn);
                    (angle, rate)
                } else {
                    let rate = player.max_turn * (fraction - 1.);
                    (heading + self.game.dt * rate, rate)
                };
                let (s, c) = angle.sin_cos();
                let step = self.game.dt * player.speed;
                Move {
                    angle,
                    rate,
                    delta: [step * c, step * s],
                }
            })
            .collect()
    }

    fn turn_error(&self, player: Player, t: usize) -> f64 {
        let span = self.game.span(player);
        let error = span / (2 * self.mesh.turn_samples) as f64;
        // A freely steering player can restore its absolute heading on the next step.
        let steps = if span >= PI { 1 } else { t };
        self.game.dt * player.speed * steps as f64 * error
    }

    fn backup(&self, r: f64, evader: &[Move], pursuer: &[Move], t: usize) -> (Value, [Move; 2]) {
        let mut best = Value::exact(f64::NEG_INFINITY);
        let mut pair = [evader[0], pursuer[0]];

        for &e in evader {
            let mut worst = Value::exact(f64::INFINITY);
            let mut reply = pursuer[0];

            for &p in pursuer {
                let [dx, dy] = relative_motion(e, p);
                let angle = dy.atan2(r + dx);
                let continuation =
                    self.interpolate((r + dx).hypot(dy), e.angle - angle, p.angle - angle, t - 1);

                let clearance = closest(r, dx, dy) - self.game.radius;
                let payoff = continuation.combine(Value::exact(clearance), f64::min);

                if payoff.estimate < worst.estimate {
                    reply = p;
                }
                worst = worst.combine(payoff, f64::min);
            }

            if worst.estimate > best.estimate {
                pair = [e, reply];
            }
            best = best.combine(worst, f64::max);
        }

        let floor = r - self.game.radius - self.game.travel(t);
        let ceiling = r - self.game.radius;
        let guard = self.guard(t);
        best.estimate = best.estimate.clamp(floor, ceiling);
        best.lower = (best.lower - self.turn_error(self.game.pursuer, t))
            .max(floor)
            .min(best.estimate)
            - guard;

        best.upper = (best.upper + self.turn_error(self.game.evader, t) + guard)
            .max(best.estimate)
            .min(ceiling);
        (best, pair)
    }

    fn guard(&self, t: usize) -> f64 {
        64. * f64::EPSILON * (t + 1) as f64 * self.mesh.spacing * self.mesh.cells as f64
    }

    /// Recompute both actions from the observed position and headings.
    /// Use the next observation with one fewer interval remaining.
    ///
    /// # Errors
    ///
    /// Rejects a nonfinite state or a remaining horizon outside `1..=steps`.
    pub fn feedback(&self, state: State, remaining: usize) -> Result<Feedback, Error> {
        let [x, y] = state.offset;
        let r = x.hypot(y);

        if remaining == 0
            || remaining > self.mesh.steps
            || !(r + self.game.travel(remaining)).is_finite()
            || !state.evader.is_finite()
            || !state.pursuer.is_finite()
        {
            return Err(Error::Invalid("feedback observation"));
        }

        let line = y.atan2(x);
        let evader = self.moves(self.game.evader, wrap(state.evader) - line);
        let pursuer = self.moves(self.game.pursuer, wrap(state.pursuer) - line);
        let (value, [e, p]) = self.backup(r, &evader, &pursuer, remaining);
        let [dx, dy] = relative_motion(e, p);
        let (sin, cos) = line.sin_cos();
        let next = State {
            offset: [x + cos * dx - sin * dy, y + sin * dx + cos * dy],
            evader: wrap(line + e.angle),
            pursuer: wrap(line + p.angle),
        };

        Ok(Feedback {
            value,
            rates: [e.rate, p.rate],
            next,
            closest: closest(r, dx, dy),
        })
    }
}

fn relative_motion(e: Move, p: Move) -> [f64; 2] {
    [e.delta[0] - p.delta[0], e.delta[1] - p.delta[1]]
}

fn closest(r: f64, dx: f64, dy: f64) -> f64 {
    let length = dx.hypot(dy);

    if length == 0. {
        return r;
    }
    let along = (-r * (dx / length)).clamp(0., length);
    (r + along * (dx / length)).hypot(along * (dy / length))
}
