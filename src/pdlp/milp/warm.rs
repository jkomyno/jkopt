//! Revalidate primal points in original coordinates. Branching scores are
//! predictions only, so no search bounds or open nodes cross a solve.

use std::borrow::Cow;

use super::branching::{Brancher, History, Transfer};
use super::{Incumbent, Indicator, Instance, MilpError, MilpSolution, Problem, Settings};
use crate::pdlp::scaling::cosine;

const POOL_LIMIT: usize = 8;

/// Reusable search information for a sequence of related MILPs.
///
/// Up to eight distinct recent incumbents are checked against the new bounds,
/// rows, integrality and indicators, then priced with the new objective. The
/// best valid one becomes the hint. A change to the matrix, objective sense,
/// integer column set or indicators starts a new sequence.
///
/// The brancher can use directional pseudocosts from the preceding search
/// when the same integer columns admit a split and the objective cosine
/// exceeds the [threshold](Self::similarity_threshold). Both directions
/// need two observations in that tree. After the initial strong branching
/// probes each direction contributes at most one observation. Its weight
/// decreases with fresh gains unless the model only restricts variable bounds.
/// Reliability, probe limits, node bounds and proofs start fresh on every call.
///
/// # Examples
///
/// ```
/// use jkopt::{Bounds, Csr, MilpStatus, MilpWarmState, Problem, Settings};
///
/// let mut p = Problem::maximize(
///     vec![1.],
///     Csr::from_triplets(1, 1, [(0, 0, 2.)])?,
///     Bounds::at_most(vec![5.])?,
///     Bounds::new(vec![0.], vec![4.])?,
/// )?;
/// let mut state = MilpWarmState::new();
/// let first = state.solve(&p, &[0], Settings::default(), 100)?;
/// assert_eq!(first.status, MilpStatus::Optimal);
/// p.set_objective(vec![3.])?;
/// let second = state.solve(&p, &[0], Settings::default(), 0)?;
/// assert_eq!(second.incumbent.unwrap().objective, 6.);
/// assert_eq!(second.best_bound, None);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug)]
pub struct MilpWarmState {
    threshold: f64,
    last: Option<Round>,
}

#[derive(Debug)]
struct Round {
    problem: Problem,
    integers: Vec<usize>,
    indicators: Vec<Indicator>,
    pool: Vec<Incumbent>,
    history: History,
    similarity: Option<f64>,
    reused: usize,
    seed: Option<f64>,
}

impl Default for MilpWarmState {
    fn default() -> Self {
        Self::new()
    }
}

impl MilpWarmState {
    /// Start an empty sequence with the default cosine threshold of 0.8.
    #[must_use]
    pub fn new() -> Self {
        Self {
            threshold: 0.8,
            last: None,
        }
    }

    /// Minimum objective cosine, excluded, for transferring pseudocosts.
    #[must_use]
    pub fn similarity_threshold(&self) -> f64 {
        self.threshold
    }

    /// Set the strict objective cosine threshold. Use 1 to reuse only points.
    ///
    /// # Errors
    ///
    /// Returns [`MilpError::InvalidSimilarityThreshold`] outside [-1, 1] or for NaN.
    pub fn set_similarity_threshold(&mut self, threshold: f64) -> Result<(), MilpError> {
        if !(-1.0..=1.0).contains(&threshold) {
            return Err(MilpError::InvalidSimilarityThreshold);
        }
        self.threshold = threshold;
        Ok(())
    }

    /// Number of verified points retained after the last solve.
    #[must_use]
    pub fn pool_len(&self) -> usize {
        self.last.as_ref().map_or(0, |r| r.pool.len())
    }

    /// Cosine used in the last solve. Absent for a new sequence or zero objective.
    #[must_use]
    pub fn similarity(&self) -> Option<f64> {
        self.last.as_ref()?.similarity
    }

    /// Number of columns for which the last search loaded a pseudocost.
    #[must_use]
    pub fn reused_columns(&self) -> usize {
        self.last.as_ref().map_or(0, |r| r.reused)
    }

    /// Repriced objective of the hint supplied to the last search, if any.
    #[must_use]
    pub fn seed_objective(&self) -> Option<f64> {
        self.last.as_ref()?.seed
    }

    /// Solve the next model, including point validation in its time budget.
    ///
    /// # Errors
    ///
    /// Returns the errors of [`solve_milp`](super::solve_milp) and leaves the
    /// previous state intact on error.
    pub fn solve(
        &mut self,
        problem: &Problem,
        integer_columns: &[usize],
        settings: Settings,
        node_limit: u64,
    ) -> Result<MilpSolution, MilpError> {
        self.solve_with_indicators(problem, integer_columns, &[], settings, node_limit)
    }

    /// Solve with conditional rows. Points always use the original columns.
    ///
    /// # Errors
    ///
    /// Returns the errors of [`solve_milp_with_indicators`](super::solve_milp_with_indicators)
    /// and leaves the previous state intact on error.
    pub fn solve_with_indicators(
        &mut self,
        problem: &Problem,
        integer_columns: &[usize],
        indicators: &[Indicator],
        settings: Settings,
        node_limit: u64,
    ) -> Result<MilpSolution, MilpError> {
        let instance = Instance::new(problem, integer_columns, indicators)?;
        let mut integers = integer_columns.to_vec();
        integers.sort_unstable();
        integers.dedup();

        let previous = self.last.as_ref().filter(|r| {
            r.integers == integers
                && r.indicators == indicators
                && r.problem.sense() == problem.sense()
                && r.problem.constraints() == problem.constraints()
        });
        let similarity = previous.and_then(|r| cosine(r.problem.objective(), problem.objective()));
        let can_split = |p: &Problem, j: usize| {
            let bounds = p.var_bounds();
            bounds.lower()[j].ceil() < bounds.upper()[j].floor()
        };

        let prior = previous
            .filter(|_| similarity.is_some_and(|s| s > self.threshold))
            .filter(|r| {
                integers
                    .iter()
                    .all(|&j| can_split(&r.problem, j) == can_split(problem, j))
            })
            .map(|r| (&r.history, transfer(&r.problem, problem)));

        let pool: Vec<_> = previous
            .into_iter()
            .flat_map(|r| &r.pool)
            .filter_map(|p| instance.checked_hint(&p.x).ok())
            .collect();

        let sign = problem.sense().sign();
        let hint = pool
            .iter()
            .min_by(|a, b| (sign * a.objective).total_cmp(&(sign * b.objective)))
            .cloned();

        let mut next = Round {
            problem: problem.clone(),
            integers,
            indicators: indicators.to_vec(),
            pool,
            history: History::default(),
            similarity,
            reused: 0,
            seed: hint.as_ref().map(|p| p.objective),
        };
        let learning = Learning {
            prior,
            next: &mut next,
            columns: None,
        };
        let mut result = super::solve(&instance, settings, node_limit, hint, Some(learning))?;

        if let Some(point) = &result.incumbent
            && let Ok(verified) = instance.checked_hint(&point.x)
        {
            next.pool.retain(|p| p.x != verified.x);
            next.pool.insert(0, verified);
            next.pool.truncate(POOL_LIMIT);
        }

        self.last = Some(next);
        result.solve_time = instance.start.elapsed();
        Ok(result)
    }
}

/// Each column of a reduced search still names one original variable.
pub(super) struct Learning<'a> {
    prior: Option<(&'a History, Transfer)>,
    next: &'a mut Round,
    columns: Option<Cow<'a, [usize]>>,
}

impl<'a> Learning<'a> {
    pub(super) fn reduced(mut self, columns: &'a [usize]) -> Self {
        // The usual single reduction needs no copy. Compose subsequent
        // maps so branch prices remain keyed by the original column.
        self.columns = Some(match self.columns {
            None => Cow::Borrowed(columns),
            Some(original) => Cow::Owned(columns.iter().map(|&j| original[j]).collect()),
        });
        self
    }

    pub(super) fn import(&mut self, brancher: &mut Brancher) {
        if let Some((prior, policy)) = self.prior {
            self.next.reused = brancher.import(prior, self.columns.as_deref(), policy);
        }
    }

    pub(super) fn export(self, brancher: Brancher) {
        self.next.history = brancher.export(self.columns.as_deref());
    }
}

fn transfer(previous: &Problem, next: &Problem) -> Transfer {
    let a = previous.var_bounds();
    let b = next.var_bounds();

    if a != b
        && previous.objective() == next.objective()
        && previous.row_bounds() == next.row_bounds()
        && (0..next.num_vars())
            .all(|j| a.lower()[j] <= b.lower()[j] && b.upper()[j] <= a.upper()[j])
    {
        Transfer::Restriction
    } else {
        Transfer::Drift
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn bounded_column(upper: f64) -> Problem {
        Problem::maximize(
            vec![1.],
            Csr::from_triplets(1, 1, [(0, 0, 1.)]).unwrap(),
            Bounds::at_most(vec![2.]).unwrap(),
            Bounds::new(vec![0.], vec![upper]).unwrap(),
        )
        .unwrap()
    }

    #[test]
    fn only_a_strict_variable_bounds_restriction_gets_full_weight() {
        let p = bounded_column(3.);
        let mut restricted = bounded_column(1.);

        assert!(matches!(transfer(&p, &p), Transfer::Drift));
        assert!(matches!(transfer(&p, &restricted), Transfer::Restriction));
        assert!(matches!(transfer(&restricted, &p), Transfer::Drift));

        let mut changed_row = restricted.clone();
        changed_row
            .set_row_bounds(Bounds::at_most(vec![0.]).unwrap())
            .unwrap();
        assert!(matches!(transfer(&p, &changed_row), Transfer::Drift));

        restricted.set_objective(vec![2.]).unwrap();
        assert!(matches!(transfer(&p, &restricted), Transfer::Drift));
    }

    #[test]
    fn nested_reductions_trade_scores_in_original_columns() {
        let p = Problem::minimize(
            vec![1.; 5],
            Csr::from_triplets(0, 5, []).unwrap(),
            Bounds::equal_to(vec![]).unwrap(),
            Bounds::new(vec![0.; 5], vec![1.; 5]).unwrap(),
        )
        .unwrap();

        let mut state = MilpWarmState::new();
        state.solve(&p, &[1, 4], Settings::default(), 10).unwrap();
        let next = state.last.as_mut().unwrap();
        let first = Learning {
            prior: None,
            next,
            columns: None,
        }
        .reduced(&[1, 2, 4]);
        assert!(matches!(first.columns, Some(Cow::Borrowed(_))));
        let second = first.reduced(&[0, 2]);
        let mut child = Brancher::new(2, 1).unwrap();

        for _ in 0..2 {
            child.observe(1, 0.5, false, 3.);
            child.observe(1, 0.5, true, 2.);
        }
        second.export(child);

        let mut check = Brancher::new(1, 1).unwrap();
        assert_eq!(check.import(&next.history, Some(&[4]), Transfer::Drift), 1);
        assert_eq!(check.import(&next.history, Some(&[2]), Transfer::Drift), 0);
    }

    #[test]
    fn stored_points_are_never_rounded_to_obtain_a_cutoff() {
        let p = bounded_column(3.);
        let mut state = MilpWarmState::new();
        state.solve(&p, &[0], Settings::default(), 100).unwrap();
        state.last.as_mut().unwrap().pool[0].x[0] = 2. - 1e-12;
        let result = state.solve(&p, &[0], Settings::default(), 0).unwrap();
        assert!(result.incumbent.is_none());
        assert_eq!(state.pool_len(), 0);
    }
}
