//! Moving-horizon feedback for a linear quadratic game in two or three dimensions.
//!
//! Players track individual goals while sharing dynamics, separation constraints
//! and a terminal rest condition. Only execute the first joint command, then
//! solve again from the measured state.
//!
//! ```
//! use jkopt_flight::gnep::{Controller, Game, State};
//!
//! let game = Game {
//!     goals: vec![[0., 0.], [2., 0.]],
//!     dt: 1., horizon: 8, effort: 0.25, alpha: 0.005,
//!     coupling: 0.12, separation: 1., max_control: 1.,
//! };
//! let mut states = vec![
//!     State { position: [0., 0.2], velocity: [0., 0.] },
//!     State { position: [2., 0.1], velocity: [0., 0.] },
//! ];
//! let mut controller = Controller::new(game, Default::default())?;
//! for _ in 0..3 {
//!     let plan = controller.step(&states)?;
//!     assert!(plan.report.residual < 1e-6);
//!     states = controller.game().advance(&states, &plan.controls[0])?;
//! }
//! # Ok::<(), jkopt_flight::gnep::Error>(())
//! ```

mod gap;
mod motion;
mod qp;

use std::fmt;

use jkopt::{Precision, Settings, Solver, Status};

use qp::Role;

const FEASIBILITY: f64 = 1e-8;
const CLEARANCE_BUFFER: f64 = 1e-10;

/// Physical position and velocity in the common coordinate frame.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct State<const D: usize = 2> {
    /// Position along each axis.
    pub position: [f64; D],
    /// Velocity along each axis.
    pub velocity: [f64; D],
}

/// Ordered double integrators with one quadratic tracking cost per player.
///
/// The acceleration of player `i` equals its command plus `coupling` times
/// the mean of the other commands. Each player pays half its squared position
/// error and speed at every sample, plus half `effort` times its squared
/// command at each interval. All players must finish at rest at their goals.
#[derive(Clone, Debug, PartialEq)]
pub struct Game<const D: usize = 2> {
    /// At least two goals, in increasing x order with gaps above `separation`.
    pub goals: Vec<[f64; D]>,
    /// Positive duration of each constant command.
    pub dt: f64,
    /// Number of intervals, at least two.
    pub horizon: usize,
    /// Positive input penalty.
    pub effort: f64,
    /// Weight on the sum of costs in the modified Nikaido–Isoda function, in (0, 1).
    pub alpha: f64,
    /// Nonnegative influence of the other inputs. See [`Self::contraction_bound`].
    pub coupling: f64,
    /// Nonnegative required distance between neighboring players along x.
    pub separation: f64,
    /// Positive absolute bound on each command component.
    pub max_control: f64,
}

/// Accuracy and computation limits. Exhaustion returns an error without a command.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Options {
    /// Strict absolute threshold for unilateral improvements and the saddle gap.
    pub tolerance: f64,
    /// Maximum pairs of joint and best-response solves per tick.
    pub round_limit: usize,
    /// Maximum solver iterations in each QP.
    pub iteration_limit: u64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            tolerance: 1e-6,
            round_limit: 32,
            iteration_limit: 20_000,
        }
    }
}

impl Options {
    fn settings(self) -> Settings {
        Settings {
            precision: Precision::F64,
            tolerance: (self.tolerance * 1e-6).clamp(1e-13, 1e-11),
            iteration_limit: self.iteration_limit,
            check_every: 8,
            ..Settings::default()
        }
    }
}

/// Physical replay of all commands, including the terminal sample.
#[derive(Clone, Debug, PartialEq)]
pub struct Rollout<const D: usize = 2> {
    /// `states[k][i]` is player `i`'s state at sample `k`. Sample zero is the observation.
    pub states: Vec<Vec<State<D>>>,
    /// Total cost of each player, including the terminal cost.
    pub costs: Vec<f64>,
    /// Largest absolute final position error or velocity component.
    pub terminal_error: f64,
    /// Lower bound on x clearance above the required gap at all Bézier control points.
    pub separation_margin: f64,
}

/// Numerical optimality bounds in cost units for one feedback step.
///
/// These use the QP multipliers, curvature and replayed trajectories. They
/// assume feasibility to the replay tolerance and floating-point accuracy.
#[derive(Clone, Debug, PartialEq)]
pub struct Report {
    /// Pairs of QP solves this tick.
    pub rounds: usize,
    /// Total iterations, including any extra solve for constrained deviations.
    pub iterations: u64,
    /// Whether a separate response solve tightened the bounds using the
    /// terminal and separation constraints on unilateral deviations.
    pub constrained_check: bool,
    /// Cost allowance for solution replay and floating-point summation.
    pub roundoff: f64,
    /// Largest entry in [`Self::gains`].
    pub residual: f64,
    /// Upper bound per player on the reduction in its own unweighted cost
    /// by changing only its own commands.
    pub gains: Vec<f64>,
    /// Upper bound on the saddle point error of the modified game.
    pub saddle_gap: f64,
    /// Lower estimate of the optimal modified Nikaido–Isoda value.
    pub lower: f64,
    /// Upper estimate of the same value.
    pub upper: f64,
}

/// A joint proposal checked against the current observation.
#[derive(Clone, Debug, PartialEq)]
pub struct Plan<const D: usize = 2> {
    /// `controls[k][i]` is player `i`'s command at interval `k`.
    pub controls: Vec<Vec<[f64; D]>>,
    /// Independent replay in physical coordinates.
    pub trajectory: Rollout<D>,
    /// Work and accuracy of the feedback solve.
    pub report: Report,
}

/// Reason why a model, rollout or feedback solve was rejected.
#[derive(Clone, Debug, PartialEq)]
pub enum Error {
    /// Invalid model parameter, budget or data shape.
    Invalid(&'static str),
    /// A command, separation or terminal condition failed.
    Infeasible,
    /// Nonfinite arithmetic or an unrepresentable QP.
    Numerical,
    /// A subproblem stopped without an optimal point.
    Qp(Status),
    /// No pair of responses met both stopping tests within the round budget.
    NotConverged {
        /// Completed response pairs.
        rounds: usize,
        /// Last unilateral improvement bound.
        residual: f64,
        /// Last saddle point error bound.
        saddle_gap: f64,
    },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Invalid(what) => write!(f, "invalid {what}"),
            Self::Infeasible => f.write_str("game constraints violated"),
            Self::Numerical => f.write_str("numerical failure in feedback game"),
            Self::Qp(status) => write!(f, "game subproblem stopped with {status:?}"),
            Self::NotConverged {
                rounds,
                residual,
                saddle_gap,
            } => write!(
                f,
                "after {rounds} rounds the unilateral bound is {residual} and the saddle gap is {saddle_gap}"
            ),
        }
    }
}

impl std::error::Error for Error {}

impl<const D: usize> Game<D> {
    /// Upper bound on the Lipschitz constant of a pair of exact responses.
    ///
    /// For coupling β the bound is `(1 − α) β² / (1 − 2β)` in the tracking
    /// and effort norm. The controller requires a strict contraction.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Invalid`] for an invalid game or insufficient curvature.
    pub fn contraction_bound(&self) -> Result<f64, Error> {
        self.validate()?;
        Ok(self.ratio())
    }

    fn ratio(&self) -> f64 {
        (1. - self.alpha) * self.coupling.powi(2) / (1. - 2. * self.coupling)
    }

    fn validate(&self) -> Result<(), Error> {
        if !matches!(D, 2 | 3) || self.goals.len() < 2 || self.horizon < 2 {
            return Err(Error::Invalid("game dimensions"));
        }

        if [self.dt, self.effort, self.max_control]
            .iter()
            .any(|&v| !v.is_finite() || v <= 0.)
            || !(0.5 * self.dt * self.dt).is_normal()
        {
            return Err(Error::Invalid("time step, effort or control bound"));
        }
        if !(self.alpha > 0. && self.alpha < 1.)
            || !(0.0..0.5).contains(&self.coupling)
            || self.ratio() >= 1.
        {
            return Err(Error::Invalid("regularization or coupling"));
        }

        if !self.separation.is_finite()
            || self.separation < 0.
            || self.goals.iter().flatten().any(|v| !v.is_finite())
            || self.goals.array_windows().any(|[a, b]| {
                let gap = b[0] - a[0];
                !gap.is_finite() || gap <= self.separation
            })
        {
            return Err(Error::Invalid("ordered goals or separation"));
        }

        // Per axis, stage and player the Hessian stores 2n+1 entries.
        // Transition, terminal and separation rows together need at most 12.
        let n = self.goals.len();
        let entries = [self.horizon, n, D, (2 * n + 1).max(12)]
            .into_iter()
            .try_fold(1_usize, usize::checked_mul);

        if entries.is_none_or(|size| u32::try_from(size).is_err()) {
            return Err(Error::Invalid("game exceeds sparse index range"));
        }
        Ok(())
    }
}

/// Reusable QP sessions with fixed matrices and updated initial conditions and costs.
pub struct Controller<const D: usize = 2> {
    game: Game<D>,
    options: Options,
    joint: Solver,
    players: Solver,
    deviations: Option<Solver>,
}

impl<const D: usize> Controller<D> {
    /// Prepare a joint proposal QP and a block of independent deviation QPs.
    ///
    /// # Errors
    ///
    /// Rejects invalid games, nonpositive budgets and unrepresentable models.
    pub fn new(game: Game<D>, options: Options) -> Result<Self, Error> {
        game.validate()?;

        if !options.tolerance.is_finite()
            || options.tolerance <= 0.
            || options.iteration_limit == 0
            || options.round_limit == 0
        {
            return Err(Error::Invalid("feedback solve options"));
        }

        let joint = game.session(Role::Joint, options.settings())?;
        let players = game.session(Role::Players, options.settings())?;
        Ok(Self {
            game,
            options,
            joint,
            players,
            deviations: None,
        })
    }

    /// The fixed dynamics, goals and limits used to build both QPs.
    #[must_use]
    pub fn game(&self) -> &Game<D> {
        &self.game
    }

    /// Replan from one observation per player. Use only the first joint command.
    ///
    /// Both QPs retain their last starting points. The joint plan must reach
    /// every goal at rest and maintain x separation, both to `1e-8` absolute.
    /// Returned commands respect the box without tolerance.
    ///
    /// # Errors
    ///
    /// Rejects invalid observations, failed QPs, failed physical replay or
    /// failure to meet both optimality bounds within the round budget.
    pub fn step(&mut self, initial: &[State<D>]) -> Result<Plan<D>, Error> {
        self.game.check_initial(initial)?;
        let start = self.game.start(initial)?;
        qp::observe(&mut self.joint, &start)?;
        qp::observe(&mut self.players, &start)?;

        let mut iterations = 0;
        let mut rounds = 0;

        loop {
            rounds += 1;
            let joint = self.game.solve(&mut self.joint, &start, Role::Joint)?;
            self.players
                .set_objective(self.game.interaction(&joint.x, 1.))
                .map_err(|_| Error::Numerical)?;
            let players = self.game.solve(&mut self.players, &start, Role::Players)?;
            self.joint
                .set_objective(self.game.interaction(&players.x, self.game.alpha - 1.))
                .map_err(|_| Error::Numerical)?;
            iterations += joint.iterations + players.iterations;

            // Both bounds use the new responses, including the updated joint objective.
            let controls = self.game.controls(&joint.x);
            let trajectory = self.game.evaluate(initial, &controls)?;
            let mut report = self.bounds(&joint, &players, &trajectory, rounds, iterations)?;
            // Resolve small values near rest as well as large ones far away.
            let target = (report.upper * 1e-8)
                .clamp(1e-18, 1e-10)
                .min(self.options.tolerance);

            if report.saddle_gap < target
                || (rounds == self.options.round_limit
                    && report.saddle_gap < self.options.tolerance)
            {
                if report.residual >= self.options.tolerance {
                    self.check_deviations(&start, &joint.x, &mut report)?;
                    iterations = report.iterations;
                }

                if report.residual < self.options.tolerance {
                    return Ok(Plan {
                        controls,
                        trajectory,
                        report,
                    });
                }
            }
            if rounds == self.options.round_limit {
                return Err(Error::NotConverged {
                    rounds,
                    residual: report.residual,
                    saddle_gap: report.saddle_gap,
                });
            }
        }
    }
}
