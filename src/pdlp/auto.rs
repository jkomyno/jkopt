//! Automatic LP and QP method selection. Fallback solvers own subsequent solves.

#[cfg(feature = "direct")]
mod absolute;
mod active;
pub(super) mod assignment;
#[cfg(feature = "direct")]
mod band;
mod corner;
#[cfg(feature = "direct")]
mod elliptic;
#[cfg(feature = "direct")]
mod equality;
#[cfg(feature = "direct")]
mod flow;
mod groups;
#[cfg(feature = "direct")]
mod margin;
#[cfg(feature = "direct")]
mod moments;
mod packing;
#[cfg(feature = "direct")]
mod reduce;
mod separable;
#[cfg(feature = "direct")]
mod states;
#[cfg(feature = "direct")]
mod tiny;
#[cfg(feature = "direct")]
mod wide;

use super::{
    Backend, Device, Instant, Point, Precision, Problem, Residuals, Settings, SettingsError,
    Solution, Solver, Status, kkt, simplex, validate_settings,
};
#[cfg(feature = "direct")]
use reduce::Reduction;

fn single_cpu_f64(settings: &Settings) -> bool {
    settings.device == Device::Cpu && settings.precision == Precision::F64 && settings.threads == 1
}

pub(super) fn validate_lp(problem: &Problem, settings: &Settings) -> Result<(), SettingsError> {
    validate_settings(settings)?;

    if !single_cpu_f64(settings) || problem.quadratic().is_some() || !problem.cones().is_empty() {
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
        if n >= 4 * m && problem.row_bounds().lower() == problem.row_bounds().upper() {
            // Column j contributes at most d_j choose 2 off-diagonal
            // pairs to the normal matrix. Counting repeats gives a cheap
            // upper bound independent of row and column order. Reserve
            // the Newton trial for at most a sixth of all possible pairs.
            let mut degrees = vec![0_u16; n];
            let mut remaining = m * (m - 1) / 12;

            for &j in a.col_idx() {
                let degree = &mut degrees[j as usize];

                if usize::from(*degree) > remaining {
                    return false;
                }
                remaining -= usize::from(*degree);
                *degree += 1;
            }

            return true;
        }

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

#[derive(Clone, Copy, PartialEq, Eq)]
enum ReductionPlan {
    Equality,
    Simplex,
    MixedInterior,
    Compact,
    Boxed,
    Propagate,
}

fn many_singletons(p: &Problem) -> bool {
    (0..p.num_rows())
        .filter(|&i| p.constraints().row(i).0.len() == 1)
        .count()
        * 16
        >= p.num_rows()
}

// On wide sparse LPs a one-sided row at zero can fix a whole group
// of variables and expose more such rows. Preserve the boxed simplex
// start when finite upper bounds are available and no column is free.
fn many_forcing_rows(p: &Problem) -> bool {
    let vars = p.var_bounds();
    let lower = vars.lower();
    let upper = vars.upper();
    let nonnegative = lower.iter().all(|&l| l == 0.) && upper.iter().all(|u| u.is_infinite());
    let free = lower
        .iter()
        .zip(upper)
        .any(|(l, u)| l.is_infinite() && u.is_infinite());

    if !nonnegative && !free {
        return false;
    }

    let rows = p.row_bounds();
    let threshold = p.num_rows().div_ceil(32);

    (0..p.num_rows())
        .filter(|&i| {
            let (cols, values) = p.constraints().row(i);
            !cols.is_empty()
                && ((rows.upper()[i] == 0. && values.iter().all(|&v| v > 0.))
                    || (rows.lower()[i] == 0. && values.iter().all(|&v| v < 0.)))
                && cols.iter().all(|&j| lower[j as usize] == 0.)
        })
        .take(threshold)
        .count()
        == threshold
}

fn reduction_plan(p: &Problem, iterations: u64) -> Option<ReductionPlan> {
    let (m, n) = (p.num_rows(), p.num_vars());

    if !cfg!(feature = "direct")
        || m < 96
        || 8 * n < 7 * m
        || n + m > 32_768
        || p.constraints().nnz() > 200_000
    {
        return None;
    }
    let rows = p.row_bounds();

    let nnz = p.constraints().nnz();
    let budget = iterations / 8 >= m as u64;

    // Very sparse, wide systems can leave cheap simplex bases after
    // substitution, even if a few rows still carry inequalities.
    if budget && (512..=1024).contains(&m) && n >= 2 * m && n <= 4 * m && nnz > n && nnz <= 3 * n {
        let ranged = rows
            .lower()
            .iter()
            .zip(rows.upper())
            .filter(|(l, u)| l != u)
            .count();

        if 10 * ranged <= m {
            return Some(ReductionPlan::Simplex);
        }
    }

    if rows.lower() == rows.upper() {
        if m < 256 || n < m {
            return None;
        }
        // Retain non-implied boxes as rows when singleton equations
        // can remove a material fraction of the basis.
        if budget && m <= 1024 && n < 2 * m && many_singletons(p) {
            return Some(ReductionPlan::Boxed);
        }
        return (m >= 512 || n < 2 * m).then_some(ReductionPlan::Equality);
    }

    if !budget {
        return None;
    }

    let equalities = rows
        .lower()
        .iter()
        .zip(rows.upper())
        .filter(|(l, u)| l == u)
        .count();

    if m >= 512
        && n >= 2 * m
        && 4 * equalities >= 3 * m
        && nnz <= 8 * n
        && p.objective().iter().filter(|&&c| c != 0.).count() * 4 <= n
        && many_forcing_rows(p)
    {
        return Some(ReductionPlan::Propagate);
    }

    // A tall sparse system can keep its short pivot rows as bounds.
    // Wide systems also benefit when most rows are equations and
    // at least half the columns have a finite upper bound.
    if 2 * equalities >= m {
        let tall = m > 1024 && n < m && nnz <= 5 * n;
        let wide_box = (512..=1024).contains(&m)
            && n >= 4 * m
            && nnz <= 6 * n
            && p.var_bounds()
                .upper()
                .iter()
                .filter(|v| v.is_finite())
                .count()
                * 2
                >= n;

        // On nonnegative variables, equality substitution can leave
        // a small Newton system without retaining upper-bound rows.
        if tall
            && p.var_bounds().lower().iter().all(|&l| l == 0.)
            && p.var_bounds().upper().iter().all(|&u| u == f64::INFINITY)
        {
            return Some(ReductionPlan::MixedInterior);
        }
        if tall || wide_box {
            return Some(ReductionPlan::Boxed);
        }
    }

    let wide = 4 * n >= 7 * m;

    if wide && (m > 1024 || 2 * n > 5 * m) {
        return None;
    }

    if 3 * equalities < m {
        if wide || m > 1024 || equalities == 0 {
            return None;
        }

        let vars = p.var_bounds();
        let fixed = vars
            .lower()
            .iter()
            .zip(vars.upper())
            .filter(|(l, u)| l == u)
            .count();

        return (fixed * 16 >= n || many_singletons(p)).then_some(ReductionPlan::Compact);
    }

    // On small or slightly tall systems the cost of substitution
    // outweighs the saved pivots when columns are dense.
    if m < 256 || n < m {
        return (m <= 1024 && nnz <= 9 * n).then_some(ReductionPlan::Simplex);
    }

    // Removing fixed columns before ordering shrinks the Newton system.
    // Prefer this trial when most columns have no direct objective cost.
    let sparse_cost = p.objective().iter().filter(|&&c| c != 0.).count() * 32 <= n;

    if sparse_cost && p.constraints().nnz() / n >= 4 {
        let vars = p.var_bounds();
        let fixed = vars
            .lower()
            .iter()
            .zip(vars.upper())
            .filter(|(l, u)| l == u)
            .count();

        if fixed * 64 >= n {
            return Some(ReductionPlan::MixedInterior);
        }
    }
    // Preserve cheap wide simplex starts and existing interior trials.
    if wide && (sparse_cost || try_interior(p, iterations)) {
        return None;
    }
    Some(ReductionPlan::Simplex)
}

// A square LP can have all rows active. In a convex QP, the Hessian
// supplies the remaining equations. Reject broad or dense graphs early.
fn local_system(p: &Problem) -> bool {
    let n = p.num_vars();
    let m = p.num_rows();
    // Even a small coupled Hessian can leave PDHG with a nearly flat
    // direction. A sparse unconstrained system has no active set to guess.
    n <= 500_000
        && (n >= 128 || (m == 0 && p.quadratic().is_some()))
        && m <= n
        && (m == n || p.quadratic().is_some())
        && p.constraints().nnz() <= 8 * n
        && p.quadratic()
            .is_none_or(|q| q.nnz() <= 9 * n && (m > 0 || !separable::diagonal(p)))
        && p.row_bounds()
            .lower()
            .iter()
            .zip(p.row_bounds().upper())
            .all(|(&lo, &hi)| lo == hi || lo.is_finite() != hi.is_finite())
}

impl Solver {
    fn local_trial(&mut self, start: Instant) -> Option<Solution> {
        let p = &self.problem;

        if self.settings.iteration_limit < 128 || self.settings.expired(start) || !local_system(p) {
            return None;
        }
        let sign = p.sense().sign();
        let rows = p.row_bounds();
        let rhs: Vec<_> = p
            .objective()
            .iter()
            .map(|c| -sign * c)
            .chain(
                rows.lower()
                    .iter()
                    .zip(rows.upper())
                    .map(|(&l, &u)| if l.is_finite() { l } else { u }),
            )
            .collect();

        let h = p.quadratic().into_iter().flat_map(|q| {
            (0..q.nrows()).flat_map(move |i| {
                let (js, vs) = q.row(i);
                js.iter()
                    .zip(vs)
                    .map(move |(&j, &v)| (i, j as usize, sign * v))
            })
        });

        let (x, y) =
            crate::banded::solve(p.constraints(), h, &rhs, || self.settings.expired(start))?;

        if y.iter().enumerate().any(|(i, &v)| {
            (v > 0. && !rows.lower()[i].is_finite()) || (v < 0. && !rows.upper()[i].is_finite())
        }) {
            return None;
        }
        let point = Point { x, y };
        let result = self.accept(&point, 1, start)?;

        if self.settings.expired(start) {
            return None;
        }
        self.center = point;

        Some(result)
    }

    /// Selects a method for an LP or convex QP on one CPU thread in `f64`.
    ///
    /// Large sparse LPs and QPs can first try a pivoted band solve of
    /// the all-active equations. The original KKT checks gate acceptance.
    ///
    /// With `direct`, tall dense QPs and compact QPs with dense Hessians
    /// can first try a dual active-set projection. For dense Hessians
    /// this includes up to 128 variables with a single equality, or 64
    /// with other row sets. Setup and each face addition or removal count
    /// as one iteration. A tall projection with one active row, an
    /// equality, can spend one more iteration refining the original
    /// equations. The time limit includes deferred fallback setup.
    /// Convex regression with uniform slope limits can instead fit a
    /// piecewise linear curve, counting each knot update as an iteration.
    /// With two fixed final observations, convex regression can try
    /// fitting one straight segment before the last interval in one step.
    /// Separable quadratic flows with disposal arcs can try up to six
    /// active-set steps. Each attempted node-price solve counts as one
    /// iteration, including a retry with all arcs free after a failed
    /// initial factorization. The retry uses one of those six steps.
    /// No step starts after a quarter of either budget is spent.
    /// Separable equality QPs with positive curvature on movable
    /// coordinates can solve for row prices and adjust active bounds.
    /// A single dense equality with finite variable bounds can use
    /// scalar price updates, counting each evaluation as one iteration.
    /// If the movable coordinates are free, fixed coordinates can have
    /// zero curvature. Each attempted face or
    /// single-bound update counts as one iteration, including refinement.
    /// At most eight steps (two for more than eight rows, enforcing
    /// at most one bound) start before half the time or a quarter of
    /// the iteration budget is spent. The original KKT check gates acceptance.
    /// If substitution of unpenalized free states leaves at most eight
    /// equality rows, automatic selection can also try that smaller model.
    /// The elimination counts as one step against the same budget.
    /// For a nonnegative common margin with free quadratic coordinates,
    /// the trial can project the dual prices instead. Dual construction
    /// and projection setup each count as a step, as does each face change.
    /// The projection reserves half the iterations and stops starting
    /// new steps after half the time. A declined structural test with
    /// no charged steps still allows the wide reduction.
    /// Wide separable QPs can drop nonnegative variables whose removal
    /// improves or preserves every constraint and the objective.
    /// With at least 128 iterations available, these wide models and
    /// moderate coupled or mixed QPs can try an interior solve first.
    /// For local two-sided constraints and a banded Hessian, the interior
    /// trial may start with up to 12 active-set steps within a quarter
    /// of the time and iteration limits. Each active-set or Newton step
    /// counts as one iteration. Together they can use half the iterations
    /// and three quarters of the time before falling back to ADMM.
    /// With at least 128 iterations available, QPs with up to eight
    /// variables and eight rows can try an active-set solve. Each dense
    /// system costs one iteration, up to twice the variable count plus one.
    /// Other box-constrained QPs start with cached ADMM steps and
    /// can try a bounded interior solve if the initial steps are insufficient.
    ///
    /// Unit assignment problems can use sparse minimum-cost matching.
    /// Packing LPs with a dominant resource in each column can use
    /// fixed-point iterations for prices and quantities.
    /// On disjoint signed unit rows with unit boxes, integral load
    /// adjustments take one selection pass, charged as one iteration.
    /// For independent weighted rows, a sweep of the price breakpoints
    /// can solve a linear or diagonal quadratic model in one iteration.
    /// Disjoint sum constraints can be reduced before simplex.
    /// Other small models use revised simplex. With the `direct` feature,
    /// larger models may start with a bounded predictor-corrector interior
    /// solve. The trial can substitute equalities and fixed variables
    /// before recovering the original primal and dual solution.
    /// A failed trial leaves the remaining budget to simplex.
    /// Use [`Self::new_simplex`] if a basis is required on every solve.
    ///
    /// # Errors
    ///
    /// Returns the errors of [`Self::new_simplex`] for LPs and
    /// [`Self::new_direct`] for quadratic models. QPs selected for a preliminary trial defer
    /// factorization until fallback. A failure then returns
    /// [`Status::NumericalError`] from [`Self::solve`].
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
            return Self::auto_qp(problem, settings);
        }
        Self::auto_lp(problem, settings)
    }

    /// Prepare a linear program. A single CPU thread in double precision
    /// uses [automatic LP selection](Self::new_auto). Other settings use
    /// [PDHG](Self::new), including its browser GPU restrictions.
    ///
    /// # Errors
    ///
    /// Returns [`SettingsError::ProblemMismatch`] for a Hessian or cones,
    /// or the error of the selected constructor.
    ///
    /// # Panics
    ///
    /// Like [`Self::new`] on a GPU in a browser. Use [`Self::new_async`] there.
    ///
    /// ```
    /// use jkopt::{Bounds, Csr, Problem, SecondOrderCone, Settings, Solver, Status};
    /// let lp = Problem::minimize(vec![-1.], Csr::from_triplets(2, 1, [(1, 0, 1.)])?,
    ///     Bounds::free(2), Bounds::new(vec![0.], vec![2.])?)?;
    /// let mut linear = Solver::new_lp(&lp, Settings::default())?;
    /// assert_eq!(linear.solve().status, Status::Optimal);
    /// let qp = lp.clone().with_quadratic(Csr::from_triplets(1, 1, [(0, 0, 1.)])?)?;
    /// let mut quadratic = Solver::new_qp(&qp, Settings::default())?;
    /// assert!((quadratic.solve().x[0] - 1.).abs() < 1e-3);
    /// let cone = lp.with_cones(vec![SecondOrderCone::new(0, vec![1., 0.])?])?;
    /// let mut conic = Solver::new_socp(&cone, Settings::default())?;
    /// assert!((conic.solve().x[0] - 1.).abs() < 1e-3);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn new_lp(problem: &Problem, settings: Settings) -> Result<Self, SettingsError> {
        if problem.quadratic().is_some() || !problem.cones().is_empty() {
            return Err(SettingsError::ProblemMismatch);
        }
        if single_cpu_f64(&settings) {
            Self::auto_lp(problem, settings)
        } else {
            Self::new(problem, settings)
        }
    }

    /// Prepare a convex quadratic program without cones. With the `direct`
    /// feature, one CPU thread in double precision uses [`Self::new_auto`].
    /// Without `direct`, the same CPU configuration may try pricing
    /// independent rows or a band solve before PDHG. Other configurations
    /// use [`Self::new`]. See [`Self::new_lp`] for a complete example.
    /// A zero Hessian is stored as a linear model.
    ///
    /// # Errors
    ///
    /// Returns [`SettingsError::ProblemMismatch`] for a missing Hessian or
    /// any cones, or the error of the selected constructor.
    ///
    /// # Panics
    ///
    /// Like [`Self::new`] on a GPU in a browser. Use [`Self::new_async`] there.
    pub fn new_qp(problem: &Problem, settings: Settings) -> Result<Self, SettingsError> {
        if problem.quadratic().is_none() || !problem.cones().is_empty() {
            return Err(SettingsError::ProblemMismatch);
        }
        #[cfg(feature = "direct")]
        if single_cpu_f64(&settings) {
            return Self::auto_qp(problem, settings);
        }
        #[cfg(not(feature = "direct"))]
        if single_cpu_f64(&settings)
            && settings.iteration_limit >= 128
            && (local_system(problem) || separable::candidate(problem))
        {
            validate_settings(&settings)?;
            return Ok(Self {
                problem: problem.clone(),
                center: Point::zero(problem),
                settings,
                backend: Backend::Auto,
            });
        }
        Self::new(problem, settings)
    }

    /// Prepare a second-order cone program, optionally with a convex
    /// quadratic objective. On one CPU thread in double precision, a linear
    /// objective with at least 64 iterations available can try eliminating
    /// square epigraphs, reducing conic assignments or solving disjoint
    /// diagonal ellipsoids whose centers satisfy the variable bounds.
    /// Single precision can also eliminate linked square epigraphs on
    /// one CPU thread with the same budget. Its Newton iterations store
    /// the matrix and variables in `f32`. The solver recovers eliminated
    /// variables and prices in `f64` and checks the original problem.
    /// For tolerances below `f32::EPSILON`, one more `f32` correction
    /// can use the residual at this point. It costs one iteration.
    /// Each pass over the active axes counts as one iteration. For constant
    /// objectives with `d + 2` leading equalities, right side `(1,1,0,…)`,
    /// and identity Lorentz blocks of size `d + 1`, a weighted FISTA trial
    /// searches for a separating ray. This trial uses at most half the
    /// iteration budget, capped at 4096 projected steps. Failed
    /// trials fall back to PDHG. With `direct`, a linear load balanced
    /// by independent disks or balls of fixed positive radii can use
    /// a sparse dual Newton solve. Sparse minimax norms with a common
    /// epigraph variable can use a reduced predictor-corrector solve.
    /// Dense equality systems with disjoint variable cones can try a
    /// primal-dual predictor-corrector step with the same budget.
    /// Small affine cone programs can also use this method on the dual,
    /// including shared variables, offsets and two-sided bounds.
    /// A sparse augmented system handles larger affine programs within
    /// limits on input size, cone storage and factor fill. Each retry
    /// with stronger diagonal regularization counts as an iteration.
    /// Each Newton step, refinement step or full assignment pass
    /// (including up to 32 sweeps over active choices) counts against the
    /// same iteration budget. See [`Self::new_lp`] for an example.
    ///
    /// # Errors
    ///
    /// Returns [`SettingsError::ProblemMismatch`] if no cone is present,
    /// or the error of [`Self::new`].
    ///
    /// # Panics
    ///
    /// Like [`Self::new`] on a GPU in a browser. Use [`Self::new_async`] there.
    pub fn new_socp(problem: &Problem, settings: Settings) -> Result<Self, SettingsError> {
        if problem.cones().is_empty() {
            return Err(SettingsError::ProblemMismatch);
        }
        let narrow_square = settings.device == Device::Cpu
            && settings.threads == 1
            && settings.precision == Precision::F32
            && super::conic::epigraph::rotated_columns(problem.constraints(), &problem.cones()[0])
                .is_some();

        if (single_cpu_f64(&settings) || narrow_square)
            && problem.quadratic().is_none()
            && settings.iteration_limit >= 64
        {
            validate_settings(&settings)?;
            return Ok(Self {
                problem: problem.clone(),
                center: Point::zero(problem),
                settings,
                backend: Backend::Auto,
            });
        }
        Self::new(problem, settings)
    }

    pub(super) async fn solve_socp(&mut self) -> Solution {
        let start = Instant::now();

        // A nonzero row bound can reject the all-zero primal before a full
        // cone and dual scan. This is the rowwise test in kkt::evaluate at
        // x = 0. Cone rows are free. Every accepted point gets the full check.
        let rows = self.problem.row_bounds();
        let zero_infeasible = self.center.x.iter().all(|&x| x == 0.)
            && rows.lower().iter().zip(rows.upper()).any(|(&l, &u)| {
                let miss = 0_f64.clamp(l, u).abs();
                miss / (1. + miss) > self.settings.tolerance
            });

        // A failed trial never changes the center. Keep its original KKT
        // check in case the deadline expires before PDHG can start.
        let initial = (!zero_infeasible).then(|| self.check_center());

        if let Some(check) = initial
            && check.worst() <= self.settings.tolerance
        {
            return self.solution_at(&self.center, check, 0, start, Status::Optimal);
        }

        let mut iterations = 0;

        let (p, settings) = (&self.problem, &self.settings);

        if settings.precision == Precision::F32 {
            if let Some(point) = super::conic::epigraph::solve(p, settings, start, &mut iterations)
                && let Some(result) = self.accept_cone(&point, iterations, start)
            {
                self.center = point;
                return result;
            }
            return self
                .pdhg_fallback(
                    start,
                    iterations,
                    initial,
                    #[cfg(feature = "direct")]
                    None,
                )
                .await;
        }

        if let Some(proof) = super::conic::ellipsoids::separate(p, settings, start, &mut iterations)
        {
            let check = initial.unwrap_or_else(|| self.check_center());
            let mut answer =
                self.solution_at(&self.center, check, iterations, start, Status::Infeasible);

            if settings.expired(start) {
                answer.status = if settings.cancelled() {
                    Status::Interrupted
                } else {
                    Status::TimeLimit
                };
            } else {
                answer.certificate = Some(proof);
            }
            return answer;
        }

        #[cfg(feature = "direct")]
        let mut partial = None;

        #[cfg(feature = "direct")]
        if let Some((point, check)) =
            super::direct::balls::solve(p, settings, start, &mut iterations, &mut partial)
        {
            // An exact row dependency can determine the load even when
            // its multipliers cannot be represented accurately enough.
            // Never replace that point with a contradictory fallback.
            let status = if settings.cancelled() {
                Status::Interrupted
            } else if settings.expired(start) {
                Status::TimeLimit
            } else if check.worst() <= settings.tolerance {
                Status::Optimal
            } else {
                Status::NumericalError
            };

            self.center = point;
            return self.solution_at(&self.center, check, iterations, start, status);
        }

        if let Some(point) = super::conic::ellipsoids::solve(p, settings, start, &mut iterations)
            .or_else(|| super::conic::epigraph::solve(p, settings, start, &mut iterations))
            .or_else(|| super::conic::assignment::solve(p, settings, start, &mut iterations))
            && let Some(result) = self.accept_cone(&point, iterations, start)
        {
            self.center = point;
            return result;
        }

        #[cfg(feature = "direct")]
        if let Some(point) = super::conic::dense::solve(p, settings, start, &mut iterations)
            .or_else(|| {
                super::direct::minimax::solve(p, settings, start, &mut iterations, &mut partial)
            })
            .or_else(|| super::conic::dense::solve_affine(p, settings, start, &mut iterations))
            .or_else(|| {
                super::direct::cone::solve_with_origin(
                    p,
                    settings,
                    start,
                    &mut iterations,
                    &self.center,
                    initial,
                    &mut partial,
                )
            })
            && let Some(result) = self.accept_cone(&point, iterations, start)
        {
            self.center = point;
            return result;
        }

        self.pdhg_fallback(
            start,
            iterations,
            initial,
            #[cfg(feature = "direct")]
            partial,
        )
        .await
    }

    // Structural and direct cone trials share the deadline with
    // verification in the original units. Keep a late point for reuse.
    fn accept_cone(&self, point: &Point, iterations: u64, start: Instant) -> Option<Solution> {
        let mut result = self.accept(point, iterations, start)?;

        if self.settings.expired(start) {
            result.status = Status::TimeLimit;
        }
        Some(result)
    }

    fn check_center(&self) -> kkt::Kkt {
        kkt::evaluate(
            &self.problem,
            &self.center.x,
            &self.center.y,
            &mut kkt::Products::default(),
        )
    }

    async fn pdhg_fallback(
        &mut self,
        start: Instant,
        iterations: u64,
        initial: Option<kkt::Kkt>,
        #[cfg(feature = "direct")] partial: Option<(Point, kkt::Kkt)>,
    ) -> Solution {
        // Include scaling, power iteration and any rejected trial in the budget.
        // On fallback the session keeps the PDHG engine and warm starts as usual.
        let setup = if self.settings.expired(start) {
            Ok(None)
        } else {
            let clock = (!self.problem.cones().is_empty()).then_some(start);
            super::Pdhg::new_until(&self.problem, &self.settings, Vec::new(), clock).await
        };

        let status = if let Ok(Some(mut pdhg)) = setup {
            let result = pdhg
                .solve(
                    &self.problem,
                    &self.settings,
                    &mut self.center,
                    start,
                    iterations,
                )
                .await;

            #[cfg(feature = "direct")]
            if result.status == Status::TimeLimit
                && let Some((point, check)) = partial
                && check.worst()
                    < result
                        .residuals
                        .primal
                        .max(result.residuals.dual)
                        .max(result.residuals.gap)
            {
                self.center = point;
                let mut retained =
                    self.solution_at(&self.center, check, result.iterations, start, result.status);
                retained.restarts = result.restarts;
                return retained;
            }
            self.backend = Backend::Pdhg(pdhg);
            return result;
        } else if setup.is_err() {
            Status::NumericalError
        } else {
            Status::TimeLimit
        };

        let check = initial.unwrap_or_else(|| self.check_center());

        // A sparse factorization can consume the remaining deadline
        // before PDHG starts. Keep the best checked point in that case too.
        #[cfg(feature = "direct")]
        if status == Status::TimeLimit
            && let Some((point, candidate)) = partial
            && candidate.worst() < check.worst()
        {
            self.center = point;
            return self.solution_at(&self.center, candidate, iterations, start, status);
        }
        self.solution_at(&self.center, check, iterations, start, status)
    }

    #[cfg(feature = "direct")]
    fn auto_qp(problem: &Problem, settings: Settings) -> Result<Self, SettingsError> {
        if (problem.num_rows() == 0 && separable::diagonal(problem))
            || (settings.iteration_limit >= 128 && local_system(problem))
            || (settings.iteration_limit >= 128 && separable::candidate(problem))
            || super::direct::projection::candidate(problem)
            || super::direct::regression::bounded(problem).is_some()
            || super::direct::regression::anchored(problem)
            || (settings.iteration_limit >= 128 && tiny::candidate(problem))
            || (settings.iteration_limit >= 128 && flow::candidate(problem))
            || (settings.iteration_limit >= 128 && elliptic::candidate(problem))
            || (settings.iteration_limit >= 128 && moments::candidate(problem))
            || (settings.iteration_limit >= 128 && absolute::candidate(problem))
            || (settings.iteration_limit >= 128 && equality::candidate(problem))
            || (settings.iteration_limit >= 128 && states::candidate(problem))
            || (settings.iteration_limit >= 128 && margin::candidate(problem))
            || (settings.iteration_limit >= 128 && wide::candidate(problem))
            || (settings.iteration_limit >= 128 && super::boost::cold_qp(problem))
        {
            validate_settings(&settings)?;
            super::validate_direct(problem, &settings)?;
            return Ok(Self {
                problem: problem.clone(),
                center: Point::zero(problem),
                settings,
                backend: Backend::Auto,
            });
        }

        let mut solver = Self::new_direct(problem, settings)?;

        if let Backend::Direct(direct) = &mut solver.backend {
            direct.enable_interior(problem);
        }
        Ok(solver)
    }

    fn auto_lp(problem: &Problem, settings: Settings) -> Result<Self, SettingsError> {
        validate_lp(problem, &settings)?;

        if settings.iteration_limit < 128
            || !(local_system(problem)
                || assignment::candidate(problem)
                || super::quota::candidate(problem)
                || separable::candidate(problem)
                || active::candidate(problem)
                || packing::candidate(problem)
                || try_interior(problem, settings.iteration_limit)
                || reduction_plan(problem, settings.iteration_limit).is_some()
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

    pub(super) fn solve_diagonal_box(&mut self) -> Option<Solution> {
        let p = &self.problem;

        let q = p.quadratic()?;

        if !single_cpu_f64(&self.settings)
            || !p.cones().is_empty()
            || (p.num_rows() != 0 && q.nnz() >= p.num_vars())
        {
            return None;
        }

        let start = Instant::now();

        if !separable::diagonal(p) {
            return None;
        }
        if self.settings.expired(start) || self.settings.iteration_limit == 0 {
            if p.num_rows() != 0 {
                return None;
            }
            let check = kkt::evaluate(p, &self.center.x, &[], &mut kkt::Products::default());
            let status = if check.worst() == 0. {
                Status::Optimal
            } else if self.settings.expired(start) {
                Status::TimeLimit
            } else {
                Status::IterationLimit
            };
            return Some(self.solution_at(&self.center, check, 0, start, status));
        }

        let point = match separable::box_minimum(p) {
            Ok(point) if p.num_rows() == 0 => point,
            Ok(_) => return None,
            Err(j) => {
                let bounds = p.var_bounds();
                let mut point = Point::zero(p);

                for (k, v) in point.x.iter_mut().enumerate() {
                    *v = 0_f64.clamp(bounds.lower()[k], bounds.upper()[k]);
                }

                let mut direction = vec![0.; p.num_vars()];
                direction[j] = -p.sense().sign() * p.objective()[j].signum();
                let proof = super::Certificate::Unbounded {
                    feasible: point.x.clone(),
                    direction,
                };

                if !proof.verify(p) {
                    return None;
                }

                let check = kkt::evaluate(p, &point.x, &point.y, &mut kkt::Products::default());
                let mut solution = self.solution_at(&point, check, 0, start, Status::Unbounded);
                solution.certificate = Some(proof);
                self.center = point;

                return Some(solution);
            }
        };

        let solution = self.accept(&point, 0, start)?;
        self.center = point;

        Some(solution)
    }

    // Small objective units, large offsets and tiny rows may allow
    // a stale starting point to meet the relative stopping tests.
    fn price_independent_rows(&self, initial: Option<&Solution>) -> bool {
        let p = &self.problem;

        if self.settings.iteration_limit < 128
            || p.num_rows() == 0
            || p.constraints().nnz() > p.num_vars()
        {
            return false;
        }

        if let Some(result) = initial {
            let r = result.residuals;
            return r.primal > 0. || r.dual > 0. || r.gap > 0.;
        }

        // Without a direct solver, try the closed form before PDHG.
        // On scaled rows, also prefer it to a dense active-set trial
        // whose pivot cutoff may discard a small active coefficient.
        let tol = self.settings.tolerance;

        p.quadratic().is_some()
            && (!cfg!(feature = "direct")
                || p.constraints()
                    .values()
                    .iter()
                    .any(|a| !(tol..=tol.recip()).contains(&a.abs())))
    }

    pub(super) async fn solve_auto(&mut self) -> Solution {
        let start = Instant::now();
        let initial = self.accept(&self.center, 0, start);

        if self.price_independent_rows(initial.as_ref())
            && let Some(point) = separable::solve(&self.problem, || self.settings.expired(start))
            && let Some(result) = self.accept(&point, 1, start)
            && (point.x != self.center.x || point.y != self.center.y)
        {
            self.center = point;
            return result;
        }

        if let Some(result) = initial
            && (self.problem.quadratic().is_some() || !result.needs_initial_pricing())
        {
            return result;
        }

        #[cfg(feature = "direct")]
        if self.problem.quadratic().is_some() {
            return self.solve_structured_qp(start);
        }

        if let Some(result) = self.local_trial(start) {
            return result;
        }

        #[cfg(not(feature = "direct"))]
        if self.problem.quadratic().is_some() {
            return self.pdhg_fallback(start, 0, None).await;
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

    #[cfg(feature = "direct")]
    fn solve_structured_qp(&mut self, start: Instant) -> Solution {
        let mut iterations = 0;

        // Edits can invalidate uniform bounds or the free endpoint.
        let mut point = if super::direct::projection::candidate(&self.problem) {
            super::direct::projection::solve(&self.problem, &self.settings, start, &mut iterations)
        } else if super::direct::regression::anchored(&self.problem) {
            super::direct::regression::fit_anchored(
                &self.problem,
                &self.settings,
                start,
                &mut iterations,
            )
        } else if let Some(bounds) = super::direct::regression::bounded(&self.problem) {
            super::direct::regression::fit_bounded(
                &self.problem,
                bounds,
                &self.settings,
                start,
                &mut iterations,
            )
        } else if self.settings.iteration_limit >= 128 && flow::candidate(&self.problem) {
            flow::solve(&self.problem, &self.settings, start, &mut iterations)
        } else if self.settings.iteration_limit >= 128 && elliptic::candidate(&self.problem) {
            elliptic::solve(&self.problem, &self.settings, start, &mut iterations)
        } else if self.settings.iteration_limit >= 128 && moments::candidate(&self.problem) {
            moments::solve(&self.problem, &self.settings, start, &mut iterations)
        } else if self.settings.iteration_limit >= 128 && absolute::candidate(&self.problem) {
            absolute::solve(&self.problem, &self.settings, start, &mut iterations)
        } else if self.settings.iteration_limit >= 128 && equality::candidate(&self.problem) {
            equality::solve(&self.problem, &self.settings, start, &mut iterations)
        } else if self.settings.iteration_limit >= 128 && states::candidate(&self.problem) {
            states::solve(&self.problem, &self.settings, start, &mut iterations)
        } else if self.settings.iteration_limit >= 128 && margin::candidate(&self.problem) {
            margin::solve(&self.problem, &self.settings, start, &mut iterations)
        } else {
            None
        };

        if point.is_none()
            && iterations == 0
            && self.settings.iteration_limit >= 128
            && wide::candidate(&self.problem)
        {
            point = wide::solve(&self.problem, &self.settings, start, &mut iterations);
        }

        if point.is_none()
            && iterations == 0
            && self.settings.iteration_limit >= 128
            && tiny::candidate(&self.problem)
        {
            point = tiny::solve(&self.problem, &self.settings, start, &mut iterations);
        }

        if point.is_none()
            && iterations == 0
            && self.settings.iteration_limit >= 128
            && let Some(candidate) =
                separable::solve(&self.problem, || self.settings.expired(start))
        {
            point = Some(candidate);
            iterations = 1;
        }

        // Preserve specialized reductions and their iteration budgets.
        if point.is_none()
            && iterations == 0
            && let Some(result) = self.local_trial(start)
        {
            return result;
        }

        // If a reduction declined the model, the ordinary cold trial
        // still has its entire budget. Never pay for the same trial twice.
        let cold = point.is_none()
            && iterations == 0
            && self.settings.iteration_limit >= 128
            && super::boost::cold_qp(&self.problem);

        if cold {
            let mut opts = self.settings.clone();
            opts.iteration_limit /= 2;
            opts.time_limit = opts.time_limit.map(|t| t - t / 4);
            point = band::fit(&self.problem, &self.settings, start, &mut iterations);

            if point.is_none() {
                point = super::boost::interior(
                    &self.problem,
                    &self.center,
                    &opts,
                    start,
                    &mut iterations,
                    super::direct::TRIAL_VALUES,
                );
            }
        }

        if let Some(point) = point
            && let Some(result) = self.accept(&point, iterations, start)
        {
            self.center = point;
            return result;
        }

        let status = if iterations >= self.settings.iteration_limit {
            Status::IterationLimit
        } else if self.settings.expired(start) {
            Status::TimeLimit
        } else if let Ok(mut direct) = super::direct::Direct::new(&self.problem) {
            if !cold {
                direct.enable_interior(&self.problem);
            }
            let result = direct.solve_since(
                &self.problem,
                &self.settings,
                &mut self.center,
                start,
                iterations,
            );

            if cold {
                direct.enable_interior(&self.problem);
            }
            self.backend = Backend::Direct(Box::new(direct));
            self.keep_point(&result);

            return result;
        } else {
            Status::NumericalError
        };

        let check = kkt::evaluate(
            &self.problem,
            &self.center.x,
            &self.center.y,
            &mut kkt::Products::default(),
        );
        self.solution_at(&self.center, check, iterations, start, status)
    }

    fn trial(&mut self, start: Instant, iterations: &mut u64) -> Option<Point> {
        let mut opts = self.settings.clone();
        opts.iteration_limit /= 2;
        opts.time_limit = opts.time_limit.map(|t| t / 2);
        // Leave room for rounding when undoing pivots and forming the gap.
        opts.tolerance = (0.25 * opts.tolerance)
            .max(f64::MIN_POSITIVE)
            .min(self.settings.tolerance);

        let expired = || opts.expired(start);

        if !expired()
            && matches!(self.backend, Backend::Auto)
            && let Some(graph) = assignment::graph(&self.problem)
        {
            self.backend = Backend::Matching(graph);
        }

        if let Backend::Matching(graph) = &self.backend
            && let Some(point) = assignment::solve(
                &self.problem,
                graph,
                iterations,
                opts.iteration_limit,
                expired,
            )
        {
            return Some(point);
        }

        if let Some(point) = super::quota::solve(&self.problem, expired) {
            *iterations += 1;
            return Some(point);
        }

        if let Some(point) = separable::solve(&self.problem, expired) {
            *iterations += 1;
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
        if let Some(point) = packing::solve(
            &self.problem,
            &self.center.y,
            iterations,
            opts.iteration_limit,
            expired,
        ) {
            return Some(point);
        }

        if active::candidate(&self.problem)
            && let Some(point) = active::solve(&self.problem, &opts, start, iterations)
        {
            return Some(point);
        }

        #[cfg(feature = "direct")]
        {
            if expired() {
                return None;
            }

            if let Some(plan) = reduction_plan(&self.problem, self.settings.iteration_limit) {
                if matches!(
                    plan,
                    ReductionPlan::Simplex
                        | ReductionPlan::Compact
                        | ReductionPlan::Boxed
                        | ReductionPlan::Propagate
                ) {
                    return reduce::simplex_trial(&self.problem, &opts, start, iterations, plan);
                }

                if let Some(r) = Reduction::new(&self.problem, expired, plan) {
                    if expired() {
                        return None;
                    }

                    let point = if assignment::candidate(&r.problem) {
                        assignment::solve(
                            &r.problem,
                            &assignment::graph(&r.problem)?,
                            iterations,
                            opts.iteration_limit,
                            expired,
                        )?
                    } else {
                        // With fixed columns removed and few nonzero costs,
                        // zero prices leave most bound pairs close to the
                        // boundary. Start farther inside the scaled box.
                        let margin = if plan == ReductionPlan::MixedInterior {
                            0.2
                        } else {
                            0.01
                        };

                        // Restarting simplex on the unreduced basis is costly.
                        // Keep the same fallback reserve as for dense columns.
                        if r.problem.num_rows() >= 1024 {
                            opts.time_limit = self.settings.time_limit.map(|t| t - t / 10);
                        }

                        super::boost::interior_with_margin(
                            &r.problem,
                            &r.project(&self.center),
                            &opts,
                            start,
                            iterations,
                            super::direct::TRIAL_VALUES,
                            margin,
                        )?
                    };
                    return Some(r.recover(point));
                }
            }

            if !expired() && try_interior(&self.problem, self.settings.iteration_limit) {
                // Dense columns make restarting simplex expensive. Give
                // the Newton trial more of the original deadline and a
                // wider initial margin, keeping its iteration cap.
                let margin = if self.problem.num_rows() >= 1024
                    && self.problem.num_vars() >= 2 * self.problem.num_rows()
                    && self.problem.constraints().nnz() >= 10 * self.problem.num_vars()
                {
                    opts.time_limit = self.settings.time_limit.map(|t| t - t / 10);
                    0.05
                } else {
                    0.01
                };

                return super::boost::interior_with_margin(
                    &self.problem,
                    &self.center,
                    &opts,
                    start,
                    iterations,
                    super::direct::TRIAL_VALUES,
                    margin,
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

        (check.worst() <= self.settings.tolerance)
            .then(|| self.solution_at(point, check, iterations, start, Status::Optimal))
    }

    fn solution_at(
        &self,
        point: &Point,
        check: kkt::Kkt,
        iterations: u64,
        start: Instant,
        status: Status,
    ) -> Solution {
        let sign = self.problem.sense().sign();
        Solution {
            status,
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
        }
    }
}

#[cfg(all(test, feature = "direct"))]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn expired_cone_solve_keeps_the_current_warm_center_and_original_prices() {
        let p = Problem::maximize(
            vec![1.],
            Csr::from_triplets(2, 1, [(1, 0, 1.)]).unwrap(),
            Bounds::free(2),
            Bounds::free(1),
        )
        .unwrap()
        .with_cones(vec![crate::SecondOrderCone::new(0, vec![1., 0.]).unwrap()])
        .unwrap();

        let mut solver = Solver::new_socp(
            &p,
            Settings {
                time_limit: Some(std::time::Duration::ZERO),
                ..Settings::default()
            },
        )
        .unwrap();

        solver.warm_start(&[0.75], &[-1., 1.]).unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::TimeLimit);
        assert_eq!(result.iterations, 0);
        assert_eq!(result.x, [0.75]);
        assert_eq!(result.y, [-1., 1.]);
        assert_eq!(result.objective, 0.75);
        assert_eq!(result.dual_objective, 1.);
        assert_eq!(result.residuals.primal, 0.);
        assert_eq!(result.residuals.dual, 0.);
        assert!((result.residuals.gap - 1. / 11.).abs() < 1e-14);

        // A trial can finish before its deadline but run out of time
        // in the original-model check. Keep its point without a timely pass.
        let point = Point {
            x: vec![1.],
            y: vec![1., -1.],
        };
        let late = solver.accept_cone(&point, 3, Instant::now()).unwrap();
        assert_eq!(late.status, Status::TimeLimit);
        assert_eq!(late.x, [1.]);
        assert_eq!(late.y, [-1., 1.]);
    }

    #[test]
    fn expired_cone_fallback_keeps_the_better_point_without_claiming_success() {
        let p = Problem::minimize(
            vec![1.],
            Csr::from_triplets(2, 1, [(0, 0, 1.)]).unwrap(),
            Bounds::free(2),
            Bounds::free(1),
        )
        .unwrap()
        .with_cones(vec![crate::SecondOrderCone::new(0, vec![0., 1.]).unwrap()])
        .unwrap();

        let mut solver = Solver::new_socp(
            &p,
            Settings {
                time_limit: Some(std::time::Duration::ZERO),
                ..Settings::default()
            },
        )
        .unwrap();

        let mut point = Point::zero(&p);
        point.x[0] = 1.01;
        point.y.copy_from_slice(&[1., -1.]);
        let check = kkt::evaluate(&p, &point.x, &point.y, &mut kkt::Products::default());
        let result = super::super::block_on(solver.pdhg_fallback(
            Instant::now(),
            7,
            None,
            Some((point, check)),
        ));
        assert_eq!(result.status, Status::TimeLimit);
        assert_eq!(result.iterations, 7);
        assert_eq!(result.x, [1.01]);
        assert_eq!(result.x, solver.center.x);
    }

    #[test]
    fn anchored_convex_fit_checks_prices_and_respects_both_endpoints() {
        let rows = (0..3).flat_map(|i| [(i, i, 1.), (i, i + 1, -2.), (i, i + 2, 1.)]);
        let mut lo = vec![f64::NEG_INFINITY; 5];
        let mut hi = vec![f64::INFINITY; 5];
        lo[3..].fill(1.);
        hi[3..].fill(1.);
        let p = Problem::minimize(
            vec![-3., -5., -1., 0., 0.],
            Csr::from_triplets(3, 5, rows).unwrap(),
            Bounds::nonnegative(3),
            Bounds::new(lo, hi).unwrap(),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(5, 5, (0..5).map(|i| (i, i, 1.))).unwrap())
        .unwrap();

        let settings = Settings {
            tolerance: 1e-9,
            ..Settings::default()
        };
        let mut solver = Solver::new_auto(&p, settings).unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal);
        assert_eq!(result.iterations, 1);
        assert_eq!(result.x, [4., 3., 2., 1., 1.]);
        assert_eq!(result.y, [1., 0., 0.]);

        // The last inequality now limits the slope and has positive price.
        solver.set_objective(vec![0.; 5]).unwrap();
        let flat = solver.solve();
        assert_eq!(flat.status, Status::Optimal);
        assert_eq!(flat.x, [1.; 5]);
        assert_eq!(flat.y, [1., 3., 6.]);

        // The best straight segment has a negative first price. The
        // unconstrained minimizer has a bend and is already feasible.
        solver.set_objective(vec![-5., -2., -1., -1., -1.]).unwrap();
        let bent = solver.solve();
        assert_eq!(bent.status, Status::Optimal);
        assert!(bent.iterations > 1);
        assert!(bent.residuals.primal <= 1e-9);
        assert!(bent.residuals.dual <= 1e-9);
        assert!(bent.residuals.gap <= 1e-9);

        for (x, expected) in bent.x.iter().zip([5., 2., 1., 1., 1.]) {
            assert!((x - expected).abs() < 1e-3);
        }
    }

    #[test]
    fn banded_maximization_releases_interior_observations() {
        // Each pair has optimum (1, 0), with a binding lower side and a
        // slack second row. The midpoint fit initially penalizes both.
        let n = 512;
        let entries = (0..n).flat_map(|j| [(j, j, -2.), (j, j ^ 1, 0.5)]);
        let p = Problem::maximize(
            [1., -0.5].repeat(n / 2),
            Csr::from_triplets(n, n, (0..n).map(|i| (i, i, 1.))).unwrap(),
            Bounds::new([1., -2.].repeat(n / 2), vec![2.; n]).unwrap(),
            Bounds::free(n),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(n, n, entries).unwrap())
        .unwrap();

        let mut steps = 0;
        let point = band::fit(&p, &Settings::default(), Instant::now(), &mut steps).unwrap();
        let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal);
        assert!(matches!(solver.backend, Backend::Auto));
        assert!((2..=12).contains(&steps));
        assert_eq!(result.iterations, steps);
        assert_eq!(result.x, point.x);

        for j in (0..n).step_by(2) {
            assert!((result.x[j] - 1.).abs() < 1e-5);
            assert!(result.x[j + 1].abs() < 1e-5);
            assert!((result.y[j] + 1.).abs() < 1e-5);
            assert_eq!(result.y[j + 1], 0.);
        }
    }

    #[test]
    fn singular_interior_fit_charges_steps_before_fallback() {
        // Once the midpoint penalties disappear, each pair has a null
        // direction. The regularized Newton system can still solve it.
        let n = 256;
        let entries = (0..n).flat_map(|j| [(j, j, 1.), (j, j ^ 1, 1.)]);
        let p = Problem::minimize(
            vec![-1.; n],
            Csr::from_triplets(n, n, (0..n).map(|i| (i, i, 1.))).unwrap(),
            Bounds::new(vec![-2.; n], vec![2.; n]).unwrap(),
            Bounds::free(n),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(n, n, entries).unwrap())
        .unwrap();

        let mut steps = 0;
        assert!(band::fit(&p, &Settings::default(), Instant::now(), &mut steps).is_none());
        assert_eq!(steps, 2);
        let mut solver = Solver::new_auto(&p, Settings::default()).unwrap();
        let result = solver.solve();
        assert_eq!(result.status, Status::Optimal);
        assert!(result.iterations > steps);

        for pair in result.x.as_chunks::<2>().0 {
            assert!((pair[0] + pair[1] - 1.).abs() < 1e-5);
        }
    }

    #[test]
    fn cold_coupled_qp_restores_equality_prices_and_rechecks_edits() {
        let n = 256;
        let entries = (0..n)
            .map(|i| (i, i, 1e6))
            .chain([(0, 1, 1e5), (1, 0, 1e5)]);

        let problem = Problem::minimize(
            vec![0.; n],
            Csr::from_triplets(1, n, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::equal_to(vec![2.]).unwrap(),
            Bounds::new(vec![-5.; n], vec![5.; n]).unwrap(),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(n, n, entries).unwrap())
        .unwrap();
        let mut solver = Solver::new_auto(&problem, Settings::default()).unwrap();

        for rhs in [2., 4.] {
            solver
                .set_row_bounds(Bounds::equal_to(vec![rhs]).unwrap())
                .unwrap();
            let result = solver.solve();
            assert_eq!(result.status, Status::Optimal);
            assert!(matches!(solver.backend, Backend::Auto));
            assert!((result.x[0] - 0.5 * rhs).abs() < 1e-5);
            assert!((result.y[0] / (5.5e5 * rhs) - 1.).abs() < 1e-5);
            assert_eq!(solver.solve().iterations, 0);
        }
    }

    #[test]
    fn forcing_rows_and_a_long_total_restore_both_prices() {
        // The first 64 rows fix pairs at zero without any fixed bounds.
        // The final equality prices a sum with 129 nonnegative terms.
        let (m, n) = (512, 1152);
        let entries = (0..m)
            .flat_map(|i| [(i, i, 1.), (i, i + m, if i < 64 { 1. } else { -1. })])
            .chain((2 * m..n).map(|j| (m - 1, j, -1.)));

        let mut cost = vec![0.; n];
        cost[0] = -2.;
        cost[m - 1] = 3.;

        let mut lo = vec![1.; m];
        let mut hi = lo.clone();
        lo[..64].fill(f64::NEG_INFINITY);
        hi[..64].fill(0.);
        let p = Problem::minimize(
            cost,
            Csr::from_triplets(m, n, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap();

        assert!(reduction_plan(&p, 4095).is_none());
        let plan = reduction_plan(&p, 4096).unwrap();
        assert!(plan == ReductionPlan::Propagate);
        let reduction = Reduction::new(&p, || false, plan).unwrap();
        assert_eq!(reduction.problem.num_rows(), 0);
        let point = reduction.recover(Point::zero(&reduction.problem));
        assert_eq!(point.y[0], -2.);
        assert_eq!(point.y[m - 1], 3.);
        assert_eq!(
            kkt::evaluate(&p, &point.x, &point.y, &mut Default::default()).worst(),
            0.
        );
    }

    #[test]
    fn sparse_simplex_reduction_requires_an_iteration_budget() {
        for (m, n, ranged) in [(128, 120, 48), (512, 1024, 0), (512, 1536, 2)] {
            let entries = (0..n).flat_map(|j| [(j % m, j, 1.), ((j + 1) % m, j, -1.)]);

            let mut upper = vec![0.; m];
            upper[..ranged].fill(1.);
            let p = Problem::minimize(
                vec![1.; n],
                Csr::from_triplets(m, n, entries).unwrap(),
                Bounds::new(vec![0.; m], upper).unwrap(),
                Bounds::nonnegative(n),
            )
            .unwrap();

            let budget = 8 * m as u64;

            assert!(reduction_plan(&p, budget) == Some(ReductionPlan::Simplex));
            assert!(reduction_plan(&p, budget - 1) != Some(ReductionPlan::Simplex));
        }
    }

    #[test]
    fn mixed_reduction_requires_equations_and_pivot_budget() {
        for (m, n) in [(2048, 2000), (512, 2048)] {
            let entries = (0..n).flat_map(|j| [(j % m, j, 1.), ((j + 1) % m, j, -1.)]);
            let a = Csr::from_triplets(m, n, entries).unwrap();
            let budget = 8 * m as u64;

            for (ranged, finite) in [
                (m / 2, n / 2),
                (m / 2 + 1, n),
                (m / 2, n / 2 - 1),
                (m / 2, 0),
            ] {
                let mut upper = vec![0.; m];
                upper[..ranged].fill(1.);
                let mut caps = vec![f64::INFINITY; n];
                caps[..finite].fill(1.);
                let p = Problem::minimize(
                    vec![1.; n],
                    a.clone(),
                    Bounds::new(vec![0.; m], upper).unwrap(),
                    Bounds::new(vec![0.; n], caps).unwrap(),
                )
                .unwrap();

                let plan = reduction_plan(&p, budget);
                assert_eq!(
                    plan == Some(ReductionPlan::Boxed),
                    ranged == m / 2 && (n < m && finite > 0 || finite >= n / 2)
                );
                assert_eq!(
                    plan == Some(ReductionPlan::MixedInterior),
                    n < m && finite == 0
                );
                assert!(reduction_plan(&p, budget - 1).is_none());
            }
        }
    }

    #[test]
    fn wide_equalities_count_pairs_independently_of_row_order() {
        let m = 384;
        let n = 4 * m;

        for (degree, stride) in [(4, 1), (4, 101), (6, 1), (6, 101)] {
            let entries =
                (0..n).flat_map(|j| (0..degree).map(move |d| ((j + d * stride) % m, j, 1.)));

            let p = Problem::minimize(
                vec![1.; n],
                Csr::from_triplets(m, n, entries).unwrap(),
                Bounds::equal_to(vec![1.; m]).unwrap(),
                Bounds::nonnegative(n),
            )
            .unwrap();

            assert_eq!(try_interior(&p, u64::MAX), degree == 4);
        }
    }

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
