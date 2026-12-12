//! Cold-start LP method selection. Once simplex takes over it owns the session.

use super::{
    Backend, Device, Instant, Point, Precision, Problem, Settings, SettingsError, Solution, Solver,
    Status, simplex, validate_settings,
};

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
fn try_interior(problem: &Problem) -> bool {
    let a = problem.constraints();
    let (m, n) = (a.nrows(), a.ncols());
    if !cfg!(feature = "direct")
        || m < 512
        || n < m + m / 2
        || n + m > 32_768
        || a.nnz() > 200_000
        || a.nnz() / m < 9
    {
        return false;
    }
    let mut degree = vec![0u8; n];
    for &j in a.col_idx() {
        let d = &mut degree[j as usize];
        *d = d.saturating_add(1);
    }
    if degree.iter().filter(|&&d| d == 1).count() > n / 2 {
        return true;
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

impl Solver {
    /// Selects a method for a linear program on one CPU thread in `f64`.
    ///
    /// Small and sparse models use revised simplex. With the `direct` feature,
    /// larger models may start with a bounded PDHG trial including interior
    /// refinement. A failed trial leaves the remaining budget to simplex.
    /// Use [`Self::new_simplex`] if a basis is required on every solve.
    ///
    /// # Errors
    ///
    /// Returns the same settings and model errors as [`Self::new_simplex`].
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
        validate_lp(problem, &settings)?;
        if settings.iteration_limit < 128 || !try_interior(problem) {
            return Self::new_simplex(problem, settings);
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
        let mut opts = self.settings.clone();
        opts.iteration_limit = (opts.iteration_limit / 2).min(512);
        opts.time_limit = opts.time_limit.map(|limit| limit / 2);
        // Leave room for rounding in the original objective and gap.
        opts.tolerance = (0.25 * opts.tolerance)
            .max(f64::MIN_POSITIVE)
            .min(self.settings.tolerance);
        let mut iterations = 0;
        let mut restarts = 0;
        if let Ok(mut trial) = Self::new(&self.problem, opts) {
            trial.center.clone_from(&self.center);
            trial.settings.time_limit = trial
                .settings
                .time_limit
                .map(|t| t.saturating_sub(start.elapsed()));
            let mut result = trial.solve();
            if result.status == Status::Optimal || result.certificate.is_some() {
                self.center = trial.center;
                result.solve_time = start.elapsed();
                return result;
            }
            iterations = result.iterations;
            restarts = result.restarts;
        }
        let mut simplex =
            simplex::Simplex::new(&self.problem).expect("LP dimensions checked at construction");
        let mut remaining = self.settings.clone();
        remaining.iteration_limit -= iterations;
        remaining.time_limit = remaining
            .time_limit
            .map(|t| t.saturating_sub(start.elapsed()));
        let mut result = simplex.solve(&self.problem, &remaining);
        self.backend = Backend::Simplex(simplex);
        result.iterations += iterations;
        result.restarts += restarts;
        result.solve_time = start.elapsed();
        result
    }
}
