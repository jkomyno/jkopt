//! Simultaneous, finite board games. Teams choose private joint routes.
//!
//! Two corridors lead to safety. Each team must randomize evenly.
//!
//! ```
//! use jkopt::{Settings, game::{Game, Scoring}};
//! let g = Game {
//!     taggers: &[vec![vec![0,1,1], vec![0,2,2]]],
//!     runners: &[vec![vec![3,1,4], vec![3,2,4]]],
//!     safe: &[4], scoring: Scoring::Repeated,
//! };
//! let s = g.solve(Settings::default())?;
//! assert!((s.lower - 0.5).abs() < 1e-8);
//! let turn = g.score(s.taggers.sample(0.1)?, s.runners.sample(0.7)?)?;
//! assert_eq!(turn.damage, [0]);
//! # Ok::<(), jkopt::game::Error>(())
//! ```

use crate::{Bounds, Csr, Problem, Settings, Solver, Status};
use std::collections::{BTreeMap, BTreeSet};
#[cfg(not(target_family = "wasm"))]
use std::time::Instant;
#[cfg(target_family = "wasm")]
use web_time::Instant;

/// How simultaneous contacts count. Stacking taggers never multiplies a hit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Scoring {
    /// One point per exposed runner per turn with contact.
    Repeated,
    /// One point per distinct runner contacted over the entire play.
    Distinct,
}

/// A joint route selects one option per member. Each route starts at turn zero.
/// All options for a member must start on the same square.
pub struct Game<'a> {
    /// Maximizing team's menus indexed by member, route, turn.
    pub taggers: &'a [Vec<Vec<u32>>],
    /// Minimizing team's menus with the same horizon and independent team size.
    pub runners: &'a [Vec<Vec<u32>>],
    /// Absorbing squares. If nonempty, every runner must arrive by the last turn.
    pub safe: &'a [u32],
    /// Rule used for the zero-sum payoff.
    pub scoring: Scoring,
}

/// Results for one pair of pure strategies.
#[derive(Debug, PartialEq, Eq)]
pub struct Outcome {
    /// Points conceded per runner.
    pub damage: Vec<usize>,
    /// First safe turn for each runner, including turn zero.
    pub escaped_at: Vec<Option<usize>>,
}

/// A correlated distribution over one team's joint actions.
#[derive(Debug)]
pub struct Policy {
    /// Zero-based route indices per action, last member varying fastest.
    pub choices: Vec<Vec<usize>>,
    /// Probability of each action in the same order.
    pub probabilities: Vec<f64>,
}

impl Policy {
    /// Select a joint action with a uniform draw in [0,1).
    /// Use independent draws for the two teams.
    ///
    /// # Errors
    /// Rejects invalid draws and malformed distributions.
    pub fn sample(&self, draw: f64) -> Result<&[usize], Error> {
        if !(0. ..1.).contains(&draw) || self.choices.len() != self.probabilities.len() {
            return Err(Error::Invalid("draw or policy size"));
        }

        let mut sum = 0.;
        let mut selected = None;
        let mut last = None;

        for (choice, &p) in self.choices.iter().zip(&self.probabilities) {
            if !p.is_finite() || p < 0. {
                return Err(Error::Invalid("probability"));
            }
            sum += p;

            if p > 0. {
                last = Some(choice);
            }

            if sum > draw && selected.is_none() {
                selected = Some(choice);
            }
        }
        if (sum - 1.).abs() > 1e-9 {
            return Err(Error::Invalid("probability sum"));
        }

        selected
            .or(last)
            .map(Vec::as_slice)
            .ok_or(Error::Invalid("empty policy"))
    }
}

/// Independently checked security bounds for the enumerated game.
#[derive(Debug)]
pub struct Solution {
    /// Joint maximizing distribution.
    pub taggers: Policy,
    /// Joint minimizing distribution.
    pub runners: Policy,
    /// Damage matrix, tagger actions by runner actions.
    pub payoff: Vec<Vec<f64>>,
    /// Least expected damage the taggers achieve against any runner action.
    pub lower: f64,
    /// Greatest expected damage the runners concede against any tagger action.
    pub upper: f64,
}

/// Failure to enumerate or solve the game.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// Malformed route, policy, draw or solver setting.
    Invalid(&'static str),
    /// The graph has no route satisfying the horizon and safety condition.
    NoRoute,
    /// Enumeration would exceed the requested or built-in work limit.
    TooLarge,
    /// No optimal LP solution was returned.
    Stopped(Status),
    /// Invalid probabilities or excessive best-response gap.
    Unverified,
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Invalid(field) => write!(f, "invalid game {field}"),
            Self::NoRoute => f.write_str("no route reaches the required destination"),
            Self::TooLarge => f.write_str("game enumeration limit exceeded"),
            Self::Stopped(s) => write!(f, "game solve stopped ({s:?})"),
            Self::Unverified => f.write_str("unverified game strategies"),
        }
    }
}

impl std::error::Error for Error {}

// Bound explicit enumeration before allocating the normal form.
const MAX_CELLS: usize = 1_000_000;
const MAX_WORK: usize = 64_000_000;

/// Enumerate directed walks of exactly `turns` moves in ascending square order.
/// Supply self-edges to permit waiting. Arrival at safety forces waiting.
/// With an empty safe set any final square is allowed.
///
/// # Errors
/// Returns an error on zero turns, no completion, or exceeding `limit`,
/// one million path entries or one million search steps. Never truncates a menu.
pub fn routes(
    edges: &[[u32; 2]],
    start: u32,
    safe: &[u32],
    turns: usize,
    limit: usize,
) -> Result<Vec<Vec<u32>>, Error> {
    if turns == 0 {
        return Err(Error::Invalid("turn count"));
    }
    if turns >= MAX_CELLS || limit == 0 {
        return Err(Error::TooLarge);
    }

    let mut graph: BTreeMap<u32, Vec<u32>> = BTreeMap::new();

    for &[a, b] in edges {
        graph.entry(a).or_default().push(b);
    }
    for neighbors in graph.values_mut() {
        neighbors.sort_unstable();
        neighbors.dedup();
    }

    let safe: BTreeSet<_> = safe.iter().copied().collect();
    let mut result = Vec::new();

    let mut path = vec![start];
    let mut cursor = vec![0usize];

    for _ in 0..MAX_CELLS {
        let Some(&v) = path.last() else {
            return if result.is_empty() {
                Err(Error::NoRoute)
            } else {
                Ok(result)
            };
        };

        let depth = path.len() - 1;

        if safe.contains(&v) || depth == turns {
            if safe.is_empty() || safe.contains(&v) {
                if result.len() >= limit.min(MAX_CELLS / (turns + 1)) {
                    return Err(Error::TooLarge);
                }

                let mut completed = path.clone();
                completed.resize(turns + 1, v);
                result.push(completed);
            }
        } else if let Some(&w) = graph.get(&v).and_then(|next| next.get(cursor[depth])) {
            cursor[depth] += 1;
            path.push(w);
            cursor.push(0);
            continue;
        }

        path.pop();
        cursor.pop();
    }
    Err(Error::TooLarge)
}

fn actions(team: &[Vec<Vec<u32>>], count: usize) -> Vec<Vec<usize>> {
    (0..count)
        .map(|mut index| {
            let mut choice = vec![0; team.len()];

            for (slot, menu) in choice.iter_mut().zip(team).rev() {
                *slot = index % menu.len();
                index /= menu.len();
            }
            choice
        })
        .collect()
}

fn count(team: &[Vec<Vec<u32>>]) -> Result<usize, Error> {
    team.iter().try_fold(1usize, |n, menu| {
        n.checked_mul(menu.len()).ok_or(Error::TooLarge)
    })
}

impl Game<'_> {
    fn validate(&self) -> Result<usize, Error> {
        let width = self
            .taggers
            .first()
            .and_then(|m| m.first())
            .map_or(0, Vec::len);

        if width < 2 || self.runners.is_empty() {
            return Err(Error::Invalid("teams or horizon"));
        }

        for menu in self.taggers.iter().chain(self.runners) {
            if menu.is_empty() || menu.iter().any(|r| r.len() != width || r[0] != menu[0][0]) {
                return Err(Error::Invalid("route length or starting square"));
            }
        }

        Ok(width)
    }

    fn exits(&self) -> Result<Vec<Vec<Option<usize>>>, Error> {
        let safe: BTreeSet<_> = self.safe.iter().copied().collect();
        self.runners
            .iter()
            .map(|menu| {
                menu.iter()
                    .map(|path| {
                        let exit = path.iter().position(|v| safe.contains(v));

                        if let Some(k) = exit {
                            if path[k..].iter().any(|&v| v != path[k]) {
                                return Err(Error::Invalid("leaving safety"));
                            }
                        } else if !safe.is_empty() {
                            return Err(Error::Invalid("missing escape"));
                        }
                        Ok(exit)
                    })
                    .collect()
            })
            .collect()
    }

    fn points(&self, a: &[usize], runner: &[u32], exit: Option<usize>) -> usize {
        let mut hits = 0;

        for t in 1..exit.unwrap_or(runner.len()) {
            if self.taggers.iter().zip(a).any(|(menu, &i)| {
                let tag = &menu[i];
                tag[t] == runner[t] || (tag[t - 1] == runner[t] && tag[t] == runner[t - 1])
            }) {
                hits += 1;

                if self.scoring == Scoring::Distinct {
                    break;
                }
            }
        }

        hits
    }

    /// Replay one pair of joint choices. A shared destination or an edge
    /// swap counts as contact after a move. Arrival at safety takes priority.
    ///
    /// # Errors
    /// Rejects inconsistent menus, invalid choices or nonabsorbing escapes.
    pub fn score(&self, a: &[usize], b: &[usize]) -> Result<Outcome, Error> {
        self.validate()?;

        for (team, choice) in [(self.taggers, a), (self.runners, b)] {
            if team.len() != choice.len()
                || team.iter().zip(choice).any(|(menu, &i)| i >= menu.len())
            {
                return Err(Error::Invalid("route choice"));
            }
        }
        let exits = self.exits()?;
        let escaped_at: Vec<_> = exits.iter().zip(b).map(|(times, &j)| times[j]).collect();
        let damage = self
            .runners
            .iter()
            .zip(b)
            .zip(&escaped_at)
            .map(|((menu, &j), &exit)| self.points(a, &menu[j], exit))
            .collect();

        Ok(Outcome { damage, escaped_at })
    }

    /// Solve the joint mixed-strategy game by one double-precision CPU simplex LP.
    /// The primal and row prices supply the two policies. A separate check
    /// evaluates every pure response. The gap must fit the absolute tolerance.
    ///
    /// # Errors
    /// Rejects invalid inputs, over one million action pairs, more than
    /// 64 million pair-turns, setup failures, stops and unverified results.
    pub fn solve(&self, mut settings: Settings) -> Result<Solution, Error> {
        let start = Instant::now();
        let width = self.validate()?;
        let n = count(self.taggers)?;
        let m = count(self.runners)?;
        let size = n.checked_mul(m).ok_or(Error::TooLarge)?;
        let work = [width, self.taggers.len(), self.runners.len()]
            .into_iter()
            .try_fold(size, usize::checked_mul);

        if size > MAX_CELLS || work.is_none_or(|v| v > MAX_WORK) {
            return Err(Error::TooLarge);
        }

        let limit = settings.time_limit;
        let control = settings.control.clone();
        let check = || {
            if control.as_ref().is_some_and(crate::Control::is_cancelled) {
                return Err(Error::Stopped(Status::Interrupted));
            }

            if limit.is_some_and(|t| start.elapsed() >= t) {
                return Err(Error::Stopped(Status::TimeLimit));
            }
            Ok(())
        };
        check()?;

        let exits = self.exits()?;
        let a = actions(self.taggers, n);
        let b = actions(self.runners, m);
        let mut payoff = Vec::with_capacity(n);

        for choice in &a {
            check()?;

            let mut row = Vec::with_capacity(m);

            for response in &b {
                let score: usize = response
                    .iter()
                    .enumerate()
                    .map(|(r, &i)| self.points(choice, &self.runners[r][i], exits[r][i]))
                    .sum();
                row.push(score as f64);
            }

            payoff.push(row);
        }

        // sum p = 1 and A^T p - v >= 0. Prices on the latter rows form q.
        let mut entries = Vec::new();

        for (i, row) in payoff.iter().enumerate() {
            entries.push((m, i, 1.));

            for (j, &v) in row.iter().enumerate() {
                if v != 0. {
                    entries.push((j, i, v));
                }
            }
        }

        entries.extend((0..m).map(|j| (j, n, -1.)));
        let matrix = Csr::from_triplets(m + 1, n + 1, entries).map_err(|_| Error::TooLarge)?;

        let mut lo = vec![0.; m + 1];

        let mut hi = vec![f64::INFINITY; m + 1];
        lo[m] = 1.;
        hi[m] = 1.;
        let rows = Bounds::new(lo, hi).map_err(|_| Error::Invalid("row bounds"))?;

        let mut lo = vec![0.; n + 1];
        lo[n] = f64::NEG_INFINITY;
        let vars = Bounds::at_least(lo).map_err(|_| Error::Invalid("variable bounds"))?;

        let mut cost = vec![0.; n + 1];
        cost[n] = -1.;
        let lp =
            Problem::minimize(cost, matrix, rows, vars).map_err(|_| Error::Invalid("matrix"))?;
        check()?;
        settings.time_limit = limit.map(|t| t.saturating_sub(start.elapsed()));
        let tolerance = settings.tolerance;
        let mut solver =
            Solver::new_simplex(&lp, settings).map_err(|_| Error::Invalid("simplex settings"))?;
        let solution = solver.solve();

        check()?;

        if solution.status != Status::Optimal {
            return Err(Error::Stopped(solution.status));
        }

        let p = normalize(&solution.x[..n], tolerance)?;
        let q = normalize(&solution.y[..m], tolerance)?;
        let lower = (0..m)
            .map(|j| {
                payoff
                    .iter()
                    .zip(&p)
                    .map(|(row, x)| row[j] * x)
                    .sum::<f64>()
            })
            .fold(f64::INFINITY, f64::min);

        let upper = payoff
            .iter()
            .map(|row| row.iter().zip(&q).map(|(x, y)| x * y).sum::<f64>())
            .fold(0., f64::max);
        check()?;

        if (upper - lower).abs() > tolerance {
            return Err(Error::Unverified);
        }

        Ok(Solution {
            taggers: Policy {
                choices: a,
                probabilities: p,
            },
            runners: Policy {
                choices: b,
                probabilities: q,
            },
            payoff,
            lower,
            upper,
        })
    }
}

fn normalize(raw: &[f64], tolerance: f64) -> Result<Vec<f64>, Error> {
    if raw.iter().any(|&p| !p.is_finite() || p < -tolerance) {
        return Err(Error::Unverified);
    }

    let mut p: Vec<_> = raw.iter().map(|&v| v.max(0.)).collect();
    let total: f64 = p.iter().sum();

    if !total.is_finite() || total <= 0. || (total - 1.).abs() > tolerance {
        return Err(Error::Unverified);
    }

    for v in &mut p {
        *v /= total;
    }

    Ok(p)
}
