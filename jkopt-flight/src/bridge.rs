//! Map a discrete game policy to joint spatial forecasts.
//!
//! Use the game and solution from the same solve. A policy draw selects
//! a complete team action. The verified score applies to committing to
//! that route once. Solving again after observing a move changes the game.
//!
//! ```
//! use jkopt::{Settings, game::{Game, Scoring}};
//! use jkopt_flight::bridge::{Bridge, Team};
//! let game = Game {
//!     taggers: &[vec![vec![0, 1], vec![0, 2]]],
//!     runners: &[vec![vec![3, 1], vec![3, 2]]],
//!     safe: &[], scoring: Scoring::Repeated,
//! };
//! let solution = game.solve(Settings::default())?;
//! let bridge = Bridge { game: &game, solution: &solution, controlled: Team::Taggers };
//! let locate = |i: u32| Some([1., f64::from(i), 0.]);
//! let play = bridge.sample([0.2, 0.8], locate)?;
//! assert_eq!(play.scenario.positions.len(), 1);
//! assert_eq!(bridge.support(Team::Runners, locate)?.len(), 2);
//! # Ok::<(), jkopt::game::Error>(())
//! ```

use crate::Scenario;
use jkopt::game::{Error, Game, Outcome, Policy, Solution};

/// Which joint policy and route menus to use.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Team {
    /// The maximizing team.
    Taggers,
    /// The minimizing team.
    Runners,
}

/// Two sampled joint choices, their discrete outcome and one continuous forecast.
#[derive(Debug)]
pub struct Play {
    /// One route index per tagger.
    pub taggers: Vec<usize>,
    /// One route index per runner.
    pub runners: Vec<usize>,
    /// Score and escape times over the full sampled routes.
    pub outcome: Outcome,
    /// Positions from turn one onward, in controlled member order.
    pub scenario: Scenario,
}

/// Borrow the menus and their solved policies for one observation.
pub struct Bridge<'a> {
    /// Source of square sequences and scoring rules.
    pub game: &'a Game<'a>,
    /// Joint distributions returned by this game's solver.
    pub solution: &'a Solution,
    /// One role will be emitted for each member of this team.
    pub controlled: Team,
}

impl Bridge<'_> {
    fn team(&self, side: Team) -> (&[Vec<Vec<u32>>], &Policy) {
        match side {
            Team::Taggers => (self.game.taggers, &self.solution.taggers),
            Team::Runners => (self.game.runners, &self.solution.runners),
        }
    }

    /// Draw once per team, in tagger then runner order. Turn zero is the
    /// observation. The first flight frame represents the first move.
    ///
    /// # Errors
    ///
    /// Returns a game error for invalid menus, policy, draws or route
    /// indices, or if a requested square has no finite position.
    pub fn sample(
        &self,
        draws: [f64; 2],
        locate: impl Fn(u32) -> Option<[f64; 3]>,
    ) -> Result<Play, Error> {
        let taggers = self.solution.taggers.sample(draws[0])?;
        let runners = self.solution.runners.sample(draws[1])?;
        let outcome = self.game.score(taggers, runners)?;
        let choices = match self.controlled {
            Team::Taggers => taggers,
            Team::Runners => runners,
        };

        let (menus, _) = self.team(self.controlled);
        let scenario = project(menus, choices, 0..menus.len(), &locate)?;

        Ok(Play {
            taggers: taggers.to_vec(),
            runners: runners.to_vec(),
            outcome,
            scenario,
        })
    }

    /// One unweighted scenario per positive-probability joint action.
    /// Opposing teams of equal size use the same member indices.
    ///
    /// # Errors
    ///
    /// Rejects different team sizes or invalid data as in [`Self::sample`].
    pub fn support(
        &self,
        source: Team,
        locate: impl Fn(u32) -> Option<[f64; 3]>,
    ) -> Result<Vec<Scenario>, Error> {
        if self.team(source).0.len() != self.team(self.controlled).0.len() {
            return Err(Error::Invalid("role count"));
        }
        self.support_mapped(source, std::convert::identity, locate)
    }

    /// Project each controlled role to a chosen source member. The mapping
    /// is shared across the full support and may repeat source members.
    ///
    /// # Errors
    ///
    /// Rejects missing source members and invalid data as in [`Self::sample`].
    pub fn support_mapped(
        &self,
        source: Team,
        map: impl Fn(usize) -> usize,
        locate: impl Fn(u32) -> Option<[f64; 3]>,
    ) -> Result<Vec<Scenario>, Error> {
        // Validate the menus and distributions once before walking the support.
        self.game.score(
            self.solution.taggers.sample(0.)?,
            self.solution.runners.sample(0.)?,
        )?;
        let roles: Vec<_> = (0..self.team(self.controlled).0.len()).map(map).collect();
        let (menus, policy) = self.team(source);

        policy
            .choices
            .iter()
            .zip(&policy.probabilities)
            .filter(|&(_, &p)| p > 0.)
            .map(|(choice, _)| project(menus, choice, roles.iter().copied(), &locate))
            .collect()
    }
}

fn project(
    menus: &[Vec<Vec<u32>>],
    choice: &[usize],
    roles: impl Iterator<Item = usize>,
    locate: &impl Fn(u32) -> Option<[f64; 3]>,
) -> Result<Scenario, Error> {
    if choice.len() != menus.len() || menus.iter().zip(choice).any(|(menu, &j)| j >= menu.len()) {
        return Err(Error::Invalid("route choice"));
    }

    let mut positions = vec![Vec::new(); menus[0][0].len() - 1];

    for i in roles {
        let menu = menus.get(i).ok_or(Error::Invalid("source member"))?;

        for (frame, &square) in positions.iter_mut().zip(&menu[choice[i]][1..]) {
            let position = locate(square)
                .filter(|p| p.iter().all(|v| v.is_finite()))
                .ok_or(Error::Invalid("square position"))?;
            frame.push(position);
        }
    }

    Ok(Scenario { positions })
}
