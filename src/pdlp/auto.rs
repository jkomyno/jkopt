//! Cold-start LP method selection. Once simplex takes over it owns the session.

mod assignment;
mod corner;
mod groups;
mod packing;
#[cfg(feature = "direct")]
mod reduce;

use super::{
    Backend, Device, Instant, Point, Precision, Problem, Residuals, Settings, SettingsError,
    Solution, Solver, Status, kkt, simplex, validate_settings,
};
#[cfg(feature = "direct")]
use reduce::Reduction;

pub(super) fn validate_lp(problem: &Problem, settings: &Settings) -> Result<(), SettingsError> {
    validate_settings(settings)?;

    if settings.device != Device::Cpu
        || settings.precision != Precision::F64
        || settings.threads != 1
        || problem.quadratic().is_some()
        || !problem.cones().is_empty()
    {
        return Err(SettingsError::UnsupportedSimplexProblem);
    }
    problem
        .num_rows()
        .checked_add(problem.num_vars())
        .ok_or(SettingsError::SimplexTooLarge)?;
    Ok(())
}

// On sparse or narrow LPs the simplex basis is usually cheaper than
// factoring the full Newton system. Singleton columns contribute little fill.
fn try_interior(problem: &Problem, iterations: u64) -> bool {
    let a = problem.constraints();
    let (m, n) = (a.nrows(), a.ncols());

    if !cfg!(feature = "direct")
        || m < 128
        || n < m
        || n + m > 32_768
        || a.nnz() > 200_000
        || a.nnz() / m < 9
    {
        return false;
    }

    if n < m + m / 2 {
        // On one-sided LPs, the Newton system couples rows that share
        // a column. Mostly local columns limit the number of long edges.
        if m < 256 || !one_sided(problem) || a.nnz() / n < 4 {
            return false;
        }
        let mut spans = vec![(m, 0usize); n];

        for i in 0..m {
            for &j in a.row(i).0 {
                let (first, last) = &mut spans[j as usize];
                *first = (*first).min(i);
                *last = i;
            }
        }

        return spans
            .iter()
            .filter(|&&(first, last)| first <= last && last - first <= m / 4)
            .count()
            * 8
            >= 7 * n;
    }
    if m < 512 {
        // The matrix-free step is available on wide, one-sided systems.
        return n >= 2 * m && a.nnz() / n >= 4 && one_sided(problem);
    }

    let mut degree = vec![0u8; n];

    for &j in a.col_idx() {
        let d = &mut degree[j as usize];
        *d = d.saturating_add(1);
    }

    if degree.iter().filter(|&&d| d == 1).count() > n / 2 {
        return true;
    }

    // A narrow LP with few singleton columns can spend more on Newton
    // factorizations than on simplex pivots. Keep the low-iteration
    // route when the budget leaves little room for a simplex solve.
    if 4 * n < 7 * m && iterations >= 4 * m as u64 {
        return false;
    }

    let rows = problem.row_bounds();
    let equalities = rows
        .lower()
        .iter()
        .zip(rows.upper())
        .filter(|(l, u)| l == u)
        .count();

    a.nnz() / n >= 4 && equalities * 5 < m * 4
}

fn one_sided(problem: &Problem) -> bool {
    let rows = problem.row_bounds();
    let vars = problem.var_bounds();
    rows.lower().iter().all(|v| v.is_infinite())
        && rows.upper().iter().all(|v| v.is_finite())
        && vars.lower().iter().all(|v| v.is_finite())
        && vars.upper().iter().all(|v| v.is_infinite())
}

fn can_reduce(p: &Problem, iterations: u64) -> bool {
    let m = p.num_rows();
    cfg!(feature = "direct")
        && m >= 512
        && p.num_vars() >= m
        && p.num_vars() + m <= 32_768
        && p.constraints().nnz() <= 200_000
        && (p.row_bounds().lower() == p.row_bounds().upper()
            || (iterations / 8 >= m as u64
                && 4 * p.num_vars() < 7 * m
                && 3 * p
                    .row_bounds()
                    .lower()
                    .iter()
                    .zip(p.row_bounds().upper())
                    .filter(|(l, u)| l == u)
                    .count()
                    >= m))
}

impl Solver {
    /// Selects a method for an LP or convex QP on one CPU thread in `f64`.
    ///
    /// With `direct`, box-constrained QPs start with cached ADMM steps and
    /// can try a bounded interior solve if the initial steps are insufficient.
    ///
    /// Unit assignment problems can use sparse minimum-cost matching.
    /// Packing LPs with a dominant resource in each column can use
    /// fixed-point iterations for prices and quantities.
    /// Disjoint sum constraints can be reduced before simplex.
    /// Other small models use revised simplex. With the `direct` feature,
    /// larger models may start with a bounded predictor-corrector interior
    /// solve. On equality LPs the trial can eliminate implied bounds
    /// by substitution and recover the original primal and dual solution.
    /// A failed trial leaves the remaining budget to simplex.
    /// Use [`Self::new_simplex`] if a basis is required on every solve.
    ///
    /// # Errors
    ///
    /// Returns the errors of [`Self::new_simplex`] for LPs and
    /// [`Self::new_direct`] for quadratic models.
    ///
    /// ```
    /// use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status};
    /// let lp = Problem::maximize(vec![1.], Csr::from_triplets(1, 1, [(0, 0, 1.)])?,
    ///     Bounds::at_most(vec![2.])?, Bounds::nonnegative(1))?;
    /// let mut solver = Solver::new_auto(&lp, Settings::default())?;
    /// let solution = solver.solve();
    /// assert_eq!(solution.status, Status::Optimal);
    /// assert_eq!(solution.x, [2.]);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn new_auto(problem: &Problem, settings: Settings) -> Result<Self, SettingsError> {
        #[cfg(feature = "direct")]
        if problem.quadratic().is_some() {
            let mut solver = Self::new_direct(problem, settings)?;

            if let Backend::Direct(direct) = &mut solver.backend {
                direct.enable_interior(problem);
            }
            return Ok(solver);
        }
        validate_lp(problem, &settings)?;

        if settings.iteration_limit < 128
            || !(assignment::candidate(problem)
                || packing::candidate(problem)
                || try_interior(problem, settings.iteration_limit)
                || can_reduce(problem, settings.iteration_limit)
                || groups::candidate(problem)
                || super::face::candidate(problem))
        {
            let simplex = simplex::Simplex::automatic(problem, settings.iteration_limit)?;
            return Ok(Self {
                problem: problem.clone(),
                center: Point::zero(problem),
                settings,
                backend: Backend::Simplex(simplex),
            });
        }
        Ok(Self {
            problem: problem.clone(),
            center: Point::zero(problem),
            settings,
            backend: Backend::Auto,
        })
    }

    pub(super) fn solve_auto(&mut self) -> Solution {
        let start = Instant::now();

        if let Some(result) = self.accept(&self.center, 0, start) {
            return result;
        }

        if let Some(point) = super::face::trial(&self.problem, || {
            self.settings.cancelled()
                || self
                    .settings
                    .time_limit
                    .is_some_and(|limit| start.elapsed() >= limit / 2)
        }) && let Some(result) = self.accept(&point, 0, start)
        {
            self.center = point;
            return result;
        }

        let mut iterations = 0;

        if let Some(point) = self.trial(start, &mut iterations)
            && let Some(result) = self.accept(&point, iterations, start)
        {
            self.center = point;
            return result;
        }
        let mut simplex =
            simplex::Simplex::automatic(&self.problem, self.settings.iteration_limit - iterations)
                .expect("LP dimensions checked at construction");

        let mut remaining = self.settings.clone();
        remaining.iteration_limit -= iterations;
        remaining.time_limit = remaining
            .time_limit
            .map(|t| t.saturating_sub(start.elapsed()));
        let mut result = simplex.solve(&self.problem, &remaining);
        self.backend = Backend::Simplex(simplex);
        result.iterations += iterations;
        result.solve_time = start.elapsed();
        result
    }

    fn trial(&self, start: Instant, iterations: &mut u64) -> Option<Point> {
        let mut opts = self.settings.clone();
        opts.iteration_limit /= 2;
        opts.time_limit = opts.time_limit.map(|t| t / 2);
        // Leave room for rounding when undoing pivots and forming the gap.
        opts.tolerance = (0.25 * opts.tolerance)
            .max(f64::MIN_POSITIVE)
            .min(self.settings.tolerance);

        let expired = || opts.expired(start);

        if let Some(point) =
            assignment::solve(&self.problem, iterations, opts.iteration_limit, expired)
        {
            return Some(point);
        }
        if !expired()
            && groups::candidate(&self.problem)
            && let Some(point) = groups::solve(&self.problem, &opts, start, iterations)
        {
            return Some(point);
        }
        if *iterations > 0 {
            return None;
        }
        if let Some(point) =
            packing::solve(&self.problem, iterations, opts.iteration_limit, expired)
        {
            return Some(point);
        }

        #[cfg(feature = "direct")]
        {
            if expired() {
                return None;
            }
            if can_reduce(&self.problem, self.settings.iteration_limit) {
                let rows = self.problem.row_bounds();

                if rows.lower() != rows.upper() {
                    return reduce::mixed_trial(&self.problem, &opts, start, iterations);
                }

                if let Some(r) = Reduction::new(&self.problem, expired) {
                    let point = if assignment::candidate(&r.problem) {
                        assignment::solve(&r.problem, iterations, opts.iteration_limit, expired)?
                    } else {
                        super::boost::interior(
                            &r.problem,
                            &r.project(&self.center),
                            &opts,
                            start,
                            iterations,
                            super::direct::TRIAL_VALUES,
                        )?
                    };
                    return Some(r.recover(point));
                }
            }
            if !expired() && try_interior(&self.problem, self.settings.iteration_limit) {
                return super::boost::interior(
                    &self.problem,
                    &self.center,
                    &opts,
                    start,
                    iterations,
                    super::direct::TRIAL_VALUES,
                );
            }
        }
        None
    }

    pub(super) fn accept(
        &self,
        point: &Point,
        iterations: u64,
        start: Instant,
    ) -> Option<Solution> {
        let check = kkt::evaluate(
            &self.problem,
            &point.x,
            &point.y,
            &mut kkt::Products::default(),
        );

        let sign = self.problem.sense().sign();
        (check.worst() <= self.settings.tolerance).then(|| Solution {
            status: Status::Optimal,
            certificate: None,
            x: point.x.clone(),
            y: point.y.iter().map(|y| y * sign).collect(),
            objective: check.primal_objective * sign,
            dual_objective: check.dual_objective * sign,
            residuals: Residuals {
                primal: check.primal,
                dual: check.dual,
                gap: check.gap,
            },
            iterations,
            restarts: 0,
            solve_time: start.elapsed(),
        })
    }
}

#[cfg(all(test, feature = "direct"))]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn narrow_one_sided_trials_depend_on_column_locality() {
        let m = 256;
        let n = 320;

        for stride in [1, 23] {
            let entries = (0..n).flat_map(|j| (0..8).map(move |d| ((j + d * stride) % m, j, 1.)));
            let p = Problem::minimize(
                vec![-1.; n],
                Csr::from_triplets(m, n, entries).unwrap(),
                Bounds::at_most(vec![1.; m]).unwrap(),
                Bounds::nonnegative(n),
            )
            .unwrap();

            assert_eq!(try_interior(&p, u64::MAX), stride == 1);
        }
    }

    #[test]
    fn narrow_lp_keeps_interior_for_tight_iteration_limits() {
        let m = 512;
        let n = 800;
        let entries = (0..m).flat_map(|i| (0..12).map(move |d| (i, (i * 12 + d) % n, 1.)));
        let a = Csr::from_triplets(m, n, entries).unwrap();
        let p = Problem::minimize(
            vec![1.; n],
            a,
            Bounds::at_most(vec![1.; m]).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap();

        assert!(try_interior(&p, 2047));
        assert!(!try_interior(&p, 2048));
    }
}
