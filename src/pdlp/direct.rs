//! Box-constrained ADMM with a sparse factorization that survives data updates.
//!
//! The step uses the quasi-definite system from the [OSQP algorithm](https://osqp.org/docs/solver/).
//! The identity block makes variable bounds part of the same projection as row bounds.

pub(super) mod balls;
pub(super) mod cone;
pub(super) mod interior;
pub(super) mod minimax;
pub(super) mod projection;
pub(super) mod regression;

use faer::dyn_stack::{MemBuffer, MemStack};
use faer::linalg::cholesky::ldlt::factor::LdltRegularization;
use faer::sparse::linalg::cholesky::{
    CholeskySymbolicParams, LdltRef, SymbolicCholesky, SymmetricOrdering,
    factorize_symbolic_cholesky,
};
use faer::sparse::{SparseColMat, SymbolicSparseColMat, Triplet};
use faer::{Conj, MatMut, Par, Side};

use super::kkt::{self, Kkt, Products};
use super::{Instant, Residuals, Settings, SettingsError, Solution, Status};
use crate::{Csr, Problem};

const PIVOT_EPSILON: f64 = 1e-14;
const PIVOT_DELTA: f64 = 1e-9;
const PRIMAL_REGULARIZATION: f64 = 1e-6;
const PENALTY: f64 = 1.0;
/// A diagonal majorizer adds damping to the primal step. Use a stronger
/// box penalty and keep the scaled equality shift at 1e-6 to start.
const MAJORIZED_BOX: f64 = 8.0;
const MAJORIZED_EQUALITY: f64 = 1e6;
/// Stronger penalty for the rows whose projection always lands on their fixed value.
const EQUALITY_PENALTY: f64 = 100.0;
const RELAXATION: f64 = 1.6;
/// Bounds on the factor that scales every setup penalty, as in OSQP.
const MIN_PENALTY_SCALE: f64 = 1e-6;
const MAX_PENALTY_SCALE: f64 = 1e6;
/// Refactor when the residual balance asks for a larger change than this
/// factor. OSQP uses 5, which left warm receding-horizon updates at a
/// penalty several times too large.
const PENALTY_TOLERANCE: f64 = 3.0;
/// Iterations before the first penalty change. Later changes wait until the
/// count doubles, so each factor serves as many iterations as preceded it.
const PENALTY_INTERVAL: u64 = 64;
const EQUILIBRATION_PASSES: usize = 10;
const MIN_SCALE: f64 = 1e-8;
const MAX_SCALE: f64 = 1e8;

/// Diagonal Ruiz scaling with `x = D x'` and `y = -E λ'`.
/// The scaled Hessian is `D Q D` and the scaled constraints are `E [A; I] D`.
struct Equilibration {
    vars: Vec<f64>,
    rows: Vec<f64>,
}

impl Equilibration {
    fn new(problem: &Problem) -> Self {
        let rows = problem.num_rows();
        let cols = problem.num_vars();
        let mut vars = vec![1.0; cols];

        let mut scale = vec![1.0; rows + cols];

        let mut col_norm = vec![0.0_f64; cols];

        let mut row_norm = vec![0.0_f64; rows + cols];

        for _ in 0..EQUILIBRATION_PASSES {
            // The variable bounds contribute one identity row per column,
            // even where the current bounds are free.
            for (col, norm) in col_norm.iter_mut().enumerate() {
                let identity = vars[col] * scale[rows + col];
                *norm = identity;
                row_norm[rows + col] = identity;
            }
            if let Some(q) = problem.quadratic() {
                for row in 0..cols {
                    let (indices, values) = q.row(row);

                    for (&col, &value) in indices.iter().zip(values) {
                        let magnitude = value.abs() * (vars[row] * vars[col as usize]);
                        col_norm[row] = col_norm[row].max(magnitude);
                    }
                }
            }
            for row in 0..rows {
                let (indices, values) = problem.constraints().row(row);
                let mut norm = 0.0_f64;

                for (&col, &value) in indices.iter().zip(values) {
                    let col = col as usize;
                    let magnitude = value.abs() * (scale[row] * vars[col]);
                    norm = norm.max(magnitude);
                    col_norm[col] = col_norm[col].max(magnitude);
                }
                row_norm[row] = norm;
            }

            let update = |(scale, norm): (&mut f64, f64)| {
                if norm > 0.0 {
                    *scale = (*scale / norm.sqrt()).clamp(MIN_SCALE, MAX_SCALE);
                }
            };
            vars.iter_mut()
                .zip(col_norm.iter().copied())
                .for_each(update);
            scale
                .iter_mut()
                .zip(row_norm.iter().copied())
                .for_each(update);
        }

        Self { vars, rows: scale }
    }
}

pub(super) struct Factorization<I: faer::Index = usize> {
    symbolic: SymbolicCholesky<I>,
    values: Vec<f64>,
    workspace: MemBuffer,
}

// Keep optional refinements from allocating a dense triangle on large LPs.
pub(super) const MAX_REFINEMENT_VALUES: usize = 8 * 1024 * 1024;
const MAX_POLISH_VALUES: usize = 2 * 1024 * 1024;
pub(super) const TRIAL_VALUES: usize = 3 * 1024 * 1024;
const MAX_QP_TRIAL_VALUES: usize = 16 * 1024 * 1024;

// Each constraint row is already a sorted column of the upper KKT
// triangle. Append its diagonal last so a refactor can update it in place.
struct Upper<I: faer::Index = usize> {
    starts: Vec<I>,
    rows: Vec<I>,
    values: Vec<f64>,
}

impl<I: faer::Index> Upper<I> {
    fn new(size: usize, off_diagonal: usize) -> Self {
        let mut starts = Vec::with_capacity(size + 1);
        starts.push(I::truncate(0));
        Self {
            starts,
            rows: Vec::with_capacity(size + off_diagonal),
            values: Vec::with_capacity(size + off_diagonal),
        }
    }

    fn push(&mut self, row: usize, value: f64) {
        debug_assert!(row <= I::MAX.zx());
        self.rows.push(I::truncate(row));
        self.values.push(value);
    }

    fn diagonal(&mut self, value: f64) {
        self.push(self.starts.len() - 1, value);
        debug_assert!(self.rows.len() <= I::MAX.zx());
        self.starts.push(I::truncate(self.rows.len()));
    }

    fn finish(self) -> SparseColMat<I, f64> {
        let n = self.starts.len() - 1;
        let pattern = SymbolicSparseColMat::new_checked(n, n, self.starts, None, self.rows);
        SparseColMat::new(pattern, self.values)
    }
}

impl Factorization {
    fn new(
        problem: &Problem,
        equilibration: &Equilibration,
        penalties: &[f64],
        diagonal: &mut [f64],
        proximal: Option<&Csr<f64>>,
    ) -> Result<(Self, SparseColMat<usize, f64>), SettingsError> {
        let cols = problem.num_vars();
        let rows = problem.num_rows();
        let size = cols
            .checked_add(rows)
            .ok_or(SettingsError::DirectFactorization)?;

        // Eliminate the variable-bound duals. Their scaled identity D
        // adds D² R to the primal diagonal without creating any fill.
        let q = problem.quadratic().filter(|_| proximal.is_none());
        let extra = q.map_or(0, |q| q.nnz() / 2);
        let mut upper = Upper::new(size, problem.constraints().nnz() + extra);

        for (j, base) in diagonal.iter_mut().enumerate() {
            // Problem validates exact symmetry, so row j supplies column j.
            if let Some(scaled) = proximal {
                *base += scaled.row(j).1.iter().map(|v| v.abs()).sum::<f64>();
            } else if let Some(q) = q {
                let (indices, values) = q.row(j);

                for (&i, &v) in indices.iter().zip(values) {
                    let i = i as usize;

                    if i > j {
                        break;
                    }
                    let scale = equilibration.vars[i] * equilibration.vars[j];
                    let value = problem.sense().sign() * v * scale;

                    if i == j {
                        *base += value;
                    } else {
                        upper.push(i, value);
                    }
                }
            }

            let d = equilibration.vars[j] * equilibration.rows[rows + j];
            upper.diagonal(*base + penalties[rows + j] * d * d);
        }

        for (row, &penalty) in penalties[..rows].iter().enumerate() {
            let (indices, values) = problem.constraints().row(row);

            for (&col, &value) in indices.iter().zip(values) {
                let col = col as usize;
                let scale = equilibration.vars[col] * equilibration.rows[row];
                upper.push(col, value * scale);
            }
            upper.diagonal(-penalty.recip());
        }

        let matrix = upper.finish();
        let mut factor = Self::analyze(&matrix, usize::MAX)?;
        factor.refactor(&matrix, None)?;
        Ok((factor, matrix))
    }

    pub(super) fn factor(
        size: usize,
        entries: &[Triplet<usize, usize, f64>],
    ) -> Result<Self, SettingsError> {
        Self::with_fill_limit(size, entries, None, MAX_POLISH_VALUES)
    }

    pub(super) fn with_fill_limit(
        size: usize,
        entries: &[Triplet<usize, usize, f64>],
        signs: Option<&[i8]>,
        max_values: usize,
    ) -> Result<Self, SettingsError> {
        let matrix = SparseColMat::try_new_from_triplets(size, size, entries)
            .map_err(|_| SettingsError::DirectFactorization)?;
        let mut factor = Self::analyze(&matrix, max_values)?;
        factor.refactor(&matrix, signs)?;
        Ok(factor)
    }
}

impl<I: faer::Index> Factorization<I> {
    fn analyze(matrix: &SparseColMat<I, f64>, max_values: usize) -> Result<Self, SettingsError> {
        Self::symbolic(matrix, max_values, SymmetricOrdering::Amd).map(Self::allocate)
    }

    fn symbolic(
        matrix: &SparseColMat<I, f64>,
        max_values: usize,
        ordering: SymmetricOrdering<'_, I>,
    ) -> Result<SymbolicCholesky<I>, SettingsError> {
        let mut params = CholeskySymbolicParams::default();

        if matches!(ordering, SymmetricOrdering::Custom(_)) {
            // The dissection leaves many small dense blocks. Allow extra
            // fill when merging these to reduce the number of GEMM calls.
            params.supernodal_params.relax = Some(&[(16, 1.), (32, 0.5), (usize::MAX, 0.25)]);
        }

        let symbolic =
            factorize_symbolic_cholesky(matrix.symbolic(), Side::Upper, ordering, params)
                .map_err(|_| SettingsError::DirectFactorization)?;

        if symbolic.len_val() > max_values {
            return Err(SettingsError::DirectFactorization);
        }

        Ok(symbolic)
    }

    fn allocate(symbolic: SymbolicCholesky<I>) -> Self {
        let values = vec![0.0; symbolic.len_val()];
        // Numeric factorization and triangular solves never overlap.
        // Reserve the larger scratch requirement once per symbolic pattern.
        let solve = symbolic.solve_in_place_scratch::<f64>(1, Par::Seq);
        let numeric = symbolic.factorize_numeric_ldlt_scratch::<f64>(Par::Seq, Default::default());
        let workspace = MemBuffer::new(solve.or(numeric));
        Self {
            symbolic,
            values,
            workspace,
        }
    }

    fn refactor(
        &mut self,
        matrix: &SparseColMat<I, f64>,
        signs: Option<&[i8]>,
    ) -> Result<(), SettingsError> {
        self.symbolic
            .factorize_numeric_ldlt(
                &mut self.values,
                matrix.as_ref(),
                Side::Upper,
                signs.map_or_else(LdltRegularization::default, |s| LdltRegularization {
                    dynamic_regularization_signs: Some(s),
                    dynamic_regularization_epsilon: PIVOT_EPSILON,
                    dynamic_regularization_delta: PIVOT_DELTA,
                }),
                Par::Seq,
                MemStack::new(&mut self.workspace),
                Default::default(),
            )
            .map_err(|_| SettingsError::DirectFactorization)?;
        Ok(())
    }

    pub(super) fn solve_in_place(&mut self, rhs: &mut [f64]) {
        let rows = rhs.len();
        LdltRef::new(&self.symbolic, &self.values).solve_in_place_with_conj(
            Conj::No,
            MatMut::from_column_major_slice_mut(rhs, rows, 1),
            Par::Seq,
            MemStack::new(&mut self.workspace),
        );
    }
}

/// The box split `z ∈ [l, u]`, with upper-positive ADMM multipliers.
struct BoxSplit {
    penalty: f64,
    scale: f64,
    lower: f64,
    upper: f64,
    z: f64,
    lambda: f64,
}

pub(super) struct Direct {
    trial_limit: Option<usize>,
    factorization: Factorization,
    /// The factored system, kept to refactor it when the penalties change.
    matrix: SparseColMat<usize, f64>,
    /// The factor applied to every setup penalty, kept between solves.
    penalty_scale: f64,
    diagonal: Vec<f64>,
    proximal: Option<Csr<f64>>,
    var_scale: Vec<f64>,
    objective: Vec<f64>,
    x: Vec<f64>,
    split: Vec<BoxSplit>,
    rhs: Vec<f64>,
    candidate_x: Vec<f64>,
    candidate_y: Vec<f64>,
    products: Products,
}

impl Direct {
    pub(super) fn new(problem: &Problem) -> Result<Self, SettingsError> {
        let cols = problem.num_vars();
        let rows = problem.num_rows();
        // Equality weights are chosen at setup. Keeping them fixed lets a
        // later bound update change the box without changing the factorization.
        let equilibration = Equilibration::new(problem);
        // For sparse equalities coupled by a much wider Hessian, keep
        // curvature out of the elimination graph. In scaled coordinates
        // D = diag(|Q| 1) makes D - Q positive semidefinite by diagonal
        // dominance. The proximal term (D - Q)(x⁺ - x) vanishes at a fixed point.
        let proximal = problem
            .quadratic()
            .filter(|q| {
                cols >= 4096
                    && rows > 0
                    && rows < cols
                    && q.nnz() > 2 * cols
                    && q.nnz() <= 16 * cols
                    && problem.constraints().nnz() <= 4 * rows
                    && (0..cols).any(|j| q.row(j).0.iter().any(|&i| j.abs_diff(i as usize) > 64))
                    && problem.row_bounds().lower() == problem.row_bounds().upper()
                    && problem
                        .var_bounds()
                        .lower()
                        .iter()
                        .chain(problem.var_bounds().upper())
                        .all(|v| v.is_finite())
            })
            .map(|q| {
                let mut scaled = q.clone();
                let signed: Vec<_> = equilibration
                    .vars
                    .iter()
                    .map(|v| v * problem.sense().sign())
                    .collect();
                scaled.scale(&equilibration.vars, &signed);
                scaled
            });

        // When curvature shrinks the primal coordinates, the corresponding
        // equality rows need larger multipliers to restore feasibility.
        // Cap the increase to keep the negative KKT diagonal away from zero.
        let penalties: Vec<_> = box_bounds(problem)
            .zip(&equilibration.rows)
            .map(|((&lo, &hi), &scale)| {
                if proximal.is_some() {
                    if lo == hi {
                        MAJORIZED_EQUALITY
                    } else {
                        MAJORIZED_BOX
                    }
                } else if lo != hi {
                    PENALTY
                } else if problem.quadratic().is_some() {
                    EQUALITY_PENALTY * scale.powi(2).clamp(1.0, EQUALITY_PENALTY)
                } else {
                    EQUALITY_PENALTY
                }
            })
            .collect();

        // Save the unpenalized diagonal to avoid subtracting nearly
        // equal quantities when the penalty decreases.
        let mut diagonal = vec![PRIMAL_REGULARIZATION; cols];
        let (factorization, matrix) = Factorization::new(
            problem,
            &equilibration,
            &penalties,
            &mut diagonal,
            proximal.as_ref(),
        )?;
        let size = factorization.symbolic.nrows();

        Ok(Self {
            trial_limit: None,
            factorization,
            matrix,
            penalty_scale: 1.0,
            diagonal,
            proximal,
            var_scale: equilibration.vars,
            objective: vec![0.0; cols],
            x: vec![0.0; cols],
            split: penalties
                .into_iter()
                .zip(equilibration.rows)
                .map(|(penalty, scale)| BoxSplit {
                    penalty,
                    scale,
                    lower: 0.0,
                    upper: 0.0,
                    z: 0.0,
                    lambda: 0.0,
                })
                .collect(),
            rhs: vec![0.0; size],
            candidate_x: vec![0.0; cols],
            candidate_y: vec![0.0; rows],
            products: Products::default(),
        })
    }

    pub(super) fn enable_interior(&mut self, problem: &Problem) {
        // A Newton trial would restore the full Hessian. Leave it for
        // the delayed rescue if the cheaper iterations stall.
        if self.proximal.is_some() {
            return;
        }

        // Off-diagonal curvature couples columns and can make each Newton
        // step more expensive than many solves on the cached ADMM factor.
        // Only expand the budget when Q adds no edges to the KKT graph.
        let fill = self.factorization.values.len();
        let expand = fill > TRIAL_VALUES
            && problem.quadratic().is_some_and(|q| {
                q.nnz() <= q.nrows()
                    && (0..q.nrows()).all(|i| q.row(i).0.iter().all(|&j| j as usize == i))
            });
        // Allow 25% headroom for double-sided rows, capped at 128 MiB
        // of numeric values in addition to the existing ADMM factor.
        self.trial_limit = Some(if expand {
            fill.saturating_add(fill / 4).min(MAX_QP_TRIAL_VALUES)
        } else {
            TRIAL_VALUES
        });
    }

    pub(super) fn solve(
        &mut self,
        problem: &Problem,
        settings: &Settings,
        center: &mut super::Point,
    ) -> Solution {
        self.solve_since(problem, settings, center, Instant::now(), 0)
    }

    pub(super) fn solve_since(
        &mut self,
        problem: &Problem,
        settings: &Settings,
        center: &mut super::Point,
        start: Instant,
        mut iterations: u64,
    ) -> Solution {
        let linear = problem.quadratic().is_none();
        let mut certificate = super::presolve::inspect(problem, center, settings, start);
        let mut next_ray_check = 64;

        let (x, y) = (&center.x, &center.y);
        let rows = problem.num_rows();
        let sign = problem.sense().sign();

        for (index, &scale) in self.var_scale.iter().enumerate() {
            self.x[index] = x[index] / scale;
            self.objective[index] = sign * problem.objective()[index] * scale;
        }
        self.candidate_x.copy_from_slice(x);
        self.candidate_y.copy_from_slice(y);
        let mut kkt = kkt::evaluate(problem, x, y, &mut self.products);

        for (index, (split, (&lower, &upper))) in
            self.split.iter_mut().zip(box_bounds(problem)).enumerate()
        {
            let (activity, lambda) = if index < rows {
                (self.products.activity[index], -y[index])
            } else {
                let col = index - rows;
                let curvature = self.products.qx.get(col).copied().unwrap_or(0.0);
                let gradient = sign * problem.objective()[col] + curvature;
                (x[col], self.products.aty[col] - gradient)
            };

            split.lower = lower * split.scale;
            split.upper = upper * split.scale;
            split.project(activity * split.scale + lambda / (split.scale * split.penalty));
        }

        let mut factored = 0_u64;
        let mut balance: Option<f64> = None;
        let regression = regression::matches(problem);
        let acceptable = |x: &[f64], y: &[f64], products: &Products, kkt: &Kkt| {
            kkt.worst() <= settings.tolerance
                && (!regression
                    || regression::accurate(problem, x, y, products, kkt, settings.tolerance))
        };

        // A changed penalty can leave a small QP stalled for thousands
        // of triangular solves. Bound the extra factor storage and allow
        // one Newton trial after the cached factor has had a long run.
        // A failed cold interior trial has already spent this solve’s budget for Newton steps.
        let rescue = iterations == 0
            && !linear
            && !regression
            && self.trial_limit.is_none()
            && self.factorization.values.len() <= TRIAL_VALUES;

        let mut trial = self
            .trial_limit
            .or_else(|| (regression || rescue).then_some(TRIAL_VALUES));

        // Give the cached factor a full penalty update on wide problems
        // where a few linking rows couple many simple bounds.
        let early = self.trial_limit.is_some()
            && self.split.len() >= 1024
            && rows >= problem.num_vars().div_ceil(16);

        // With a finite box on every variable, ADMM can often close
        // the gap at the first penalty adjustment without a second factor.
        let boxed = early
            && problem
                .var_bounds()
                .lower()
                .iter()
                .zip(problem.var_bounds().upper())
                .all(|(l, u)| l.is_finite() && u.is_finite());

        // On small QPs with expensive cached solves, check halfway
        // through the usual warmup. Keep ADMM if it is already close.
        let check_progress = iterations == 0
            && settings.iteration_limit >= 128
            && self.trial_limit == Some(TRIAL_VALUES)
            && !linear
            && !regression
            && (8..=1024).contains(&problem.num_vars())
            && self.split.len() < 1024;

        let warmup = if rescue {
            1024
        } else if (early && !boxed)
            || (self.trial_limit.is_some() && !linear && super::boost::mixed_rows(problem))
        {
            16
        } else {
            128
        };

        let status = loop {
            if let Some(proof) = &certificate {
                break proof.status();
            }

            if !kkt.worst().is_finite() {
                break Status::NumericalError;
            }
            if acceptable(&self.candidate_x, &self.candidate_y, &self.products, &kkt) {
                break Status::Optimal;
            }

            settings.report(iterations);

            if iterations >= settings.iteration_limit {
                break Status::IterationLimit;
            }

            if settings.expired(start) {
                break Status::TimeLimit;
            }

            let slow = check_progress
                && (64..128).contains(&iterations)
                && kkt.worst() > 4. * settings.tolerance.sqrt();

            // Try the structured fit once. If it fails, fall back to the
            // regular budgeted interior trial and cached ADMM factor.
            let attempt = if regression && iterations == 0 {
                regression::fit(problem, settings, start, &mut iterations)
            } else if (iterations >= warmup || slow)
                && (!rescue || factored > 0)
                && let Some(budget) = trial.take()
            {
                let mut options = settings.clone();

                if regression {
                    options.tolerance = options.tolerance.min(1e-7);
                }

                // Reserve time for resuming ADMM when the trial fails.
                options.time_limit = settings
                    .time_limit
                    .map(|t| if early { t - t / 10 } else { t / 2 });

                if options.expired(start) {
                    None
                } else {
                    super::boost::interior(
                        problem,
                        center,
                        &options,
                        start,
                        &mut iterations,
                        budget,
                    )
                }
            } else {
                None
            };
            if let Some(point) = attempt {
                let checked = kkt::evaluate(problem, &point.x, &point.y, &mut self.products);

                if acceptable(&point.x, &point.y, &self.products, &checked) {
                    self.candidate_x = point.x;
                    self.candidate_y = point.y;
                    kkt = checked;
                    break Status::Optimal;
                }
            }

            if iterations >= settings.iteration_limit {
                break Status::IterationLimit;
            }
            if settings.expired(start) {
                break Status::TimeLimit;
            }

            if let Some(balance) = balance.take() {
                let scale =
                    (self.penalty_scale * balance).clamp(MIN_PENALTY_SCALE, MAX_PENALTY_SCALE);

                let factor = scale / self.penalty_scale;

                if !(PENALTY_TOLERANCE.recip()..=PENALTY_TOLERANCE).contains(&factor) {
                    if self.rescale(factor).is_err() {
                        break Status::NumericalError;
                    }

                    factored = iterations;
                }
            }

            let spacing = u64::from(settings.check_every);
            let batch = iterations
                .max(1)
                .min(spacing)
                .min(settings.iteration_limit - iterations);

            for _ in 0..batch {
                self.step();
                iterations += 1;

                if settings.expired(start) {
                    break;
                }
            }

            for ((x, scaled), scale) in self
                .candidate_x
                .iter_mut()
                .zip(&self.x)
                .zip(&self.var_scale)
            {
                *x = scaled * scale;
            }

            for (y, split) in self.candidate_y.iter_mut().zip(&self.split) {
                *y = -split.lambda * split.scale;
            }
            if linear || iterations >= next_ray_check {
                next_ray_check = iterations.saturating_mul(2);
                certificate = super::certificate::detect(
                    problem,
                    center,
                    &self.candidate_x,
                    &self.candidate_y,
                );
                center.x.copy_from_slice(&self.candidate_x);
                center.y.copy_from_slice(&self.candidate_y);
            }

            kkt = kkt::evaluate(
                problem,
                &self.candidate_x,
                &self.candidate_y,
                &mut self.products,
            );

            if iterations >= PENALTY_INTERVAL.max(factored.saturating_mul(2)) {
                balance = Some(self.balance(rows, &kkt));
            }
        };

        Solution {
            status,
            certificate,
            x: self.candidate_x.clone(),
            y: self.candidate_y.iter().map(|y| sign * y).collect(),
            objective: sign * kkt.primal_objective,
            dual_objective: sign * kkt.dual_objective,
            residuals: Residuals {
                primal: kkt.primal,
                dual: kkt.dual,
                gap: kkt.gap,
            },
            iterations,
            restarts: 0,
            solve_time: start.elapsed(),
        }
    }

    /// OSQP's penalty update, measured as the stopping test measures: the
    /// square root of the ratio between the primal and dual sides. Each side
    /// is its ADMM residual over the scale of the matching stopping measure,
    /// or its share of the duality gap when that is larger. With ADMM
    /// multipliers the gap is `xᵀ r_d − λᵀ r_p`, so a residual that is small
    /// next to its own terms can still hold the gap open. Reads the products
    /// of the latest evaluation of the current iterate.
    fn balance(&self, rows: usize, kkt: &Kkt) -> f64 {
        let (mut primal, mut primal_gap) = (0.0_f64, 0.0_f64);

        for (index, split) in self.split.iter().enumerate() {
            let value = if index < rows {
                self.products.activity[index]
            } else {
                self.candidate_x[index - rows]
            };

            let residual = value - split.z / split.scale;
            primal += residual * residual;
            primal_gap += split.lambda * split.scale * residual;
        }

        let (mut dual, mut dual_gap) = (0.0_f64, 0.0_f64);

        for (col, (&scale, &cost)) in self.var_scale.iter().zip(&self.objective).enumerate() {
            let bound = &self.split[rows + col];
            let curvature = self.products.qx.get(col).copied().unwrap_or(0.0);
            let residual =
                curvature + cost / scale + bound.lambda * bound.scale - self.products.aty[col];
            dual += residual * residual;
            dual_gap += self.candidate_x[col] * residual;
        }

        let objective = 1.0 + kkt.primal_objective.abs() + kkt.dual_objective.abs();
        let primal = (primal.sqrt() / kkt.primal_scale).max(primal_gap.abs() / objective);
        let dual = (dual.sqrt() / kkt.dual_scale).max(dual_gap.abs() / objective);

        (primal / dual.max(f64::MIN_POSITIVE)).sqrt()
    }

    /// Multiplies every penalty by `factor` and refactors the cached system.
    fn rescale(&mut self, factor: f64) -> Result<(), SettingsError> {
        let cols = self.x.len();

        let (rows, bounds) = self.split.split_at(self.candidate_y.len());

        for (j, split) in bounds.iter().enumerate() {
            let d = self.var_scale[j] * split.scale;
            let diagonal = self.matrix.col_range(j).end - 1;
            self.matrix.val_mut()[diagonal] = self.diagonal[j] + split.penalty * factor * d * d;
        }

        for (index, split) in rows.iter().enumerate() {
            let col = cols + index;
            let diagonal = self.matrix.row_idx_of_col(col).position(|row| row == col);
            let diagonal = diagonal.expect("every penalty has a diagonal entry");
            self.matrix.val_of_col_mut(col)[diagonal] = -(split.penalty * factor).recip();
        }

        self.factorization.refactor(&self.matrix, None)?;
        self.penalty_scale *= factor;

        for split in &mut self.split {
            split.penalty *= factor;
        }
        Ok(())
    }

    fn step(&mut self) {
        let (primal, dual) = self.rhs.split_at_mut(self.x.len());

        let bounds = &self.split[dual.len()..];

        for (j, (rhs, split)) in primal.iter_mut().zip(bounds).enumerate() {
            let d = self.var_scale[j] * split.scale;
            *rhs = PRIMAL_REGULARIZATION * self.x[j] - self.objective[j]
                + d * (split.penalty * split.z - split.lambda);
        }

        if let Some(q) = &self.proximal {
            for (j, ((rhs, &d), &x)) in primal
                .iter_mut()
                .zip(&self.diagonal)
                .zip(&self.x)
                .enumerate()
            {
                *rhs += (d - PRIMAL_REGULARIZATION) * x - q.row_dot(j, &self.x);
            }
        }

        for (rhs, split) in dual.iter_mut().zip(&self.split) {
            *rhs = split.z - split.lambda / split.penalty;
        }
        self.factorization.solve_in_place(&mut self.rhs);
        let (primal, dual) = self.rhs.split_at(self.x.len());

        // The projection needs only the solved step. Update x separately
        // so that the dense relaxation reads and writes contiguous slices.
        let bounds = &mut self.split[dual.len()..];

        for ((split, &column), &step) in bounds.iter_mut().zip(&self.var_scale).zip(primal) {
            let activity = column * split.scale * step;
            split.project(
                split.z + RELAXATION * (activity - split.z) + split.lambda / split.penalty,
            );
        }

        for (x, &step) in self.x.iter_mut().zip(primal) {
            *x += RELAXATION * (step - *x);
        }

        for (split, step) in self.split.iter_mut().zip(dual) {
            // The lower block provides B x̃ = z + (ν − λ) / ρ without a sparse product.
            let multiplier = RELAXATION * step + (1.0 - RELAXATION) * split.lambda;
            split.project(split.z + multiplier / split.penalty);
        }
    }
}

impl BoxSplit {
    fn project(&mut self, value: f64) {
        self.z = value.clamp(self.lower, self.upper);
        self.lambda = self.penalty * (value - self.z);
    }
}

fn box_bounds(problem: &Problem) -> impl Iterator<Item = (&f64, &f64)> {
    let rows = problem.row_bounds();
    let vars = problem.var_bounds();
    rows.lower()
        .iter()
        .chain(vars.lower())
        .zip(rows.upper().iter().chain(vars.upper()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Bounds;

    #[test]
    fn coupled_box_majorization_preserves_original_curvature_and_prices() {
        check_coupled_box(4096);
        check_coupled_box(4098);
    }

    fn check_coupled_box(n: usize) {
        let q = Csr::from_triplets(
            n,
            n,
            (0..n).flat_map(|j| {
                [
                    (j, j, -4.),
                    (j, (j + 1031) % n, -1.),
                    (j, (j + n - 1031) % n, -1.),
                ]
            }),
        )
        .unwrap();

        let problem = Problem::maximize(
            (0..n).map(|j| if j % 2 == 0 { -1. } else { 0. }).collect(),
            Csr::from_triplets(n / 2, n, (0..n).map(|j| (j / 2, j, 1.))).unwrap(),
            Bounds::equal_to(vec![1.; n / 2]).unwrap(),
            Bounds::new(vec![0.; n], vec![1.; n]).unwrap(),
        )
        .unwrap()
        .with_quadratic(q)
        .unwrap();
        let mut direct = Direct::new(&problem).unwrap();
        assert!(direct.proximal.is_some());
        let mut center = crate::pdlp::Point::zero(&problem);
        let settings = Settings {
            tolerance: 1e-9,
            iteration_limit: 512,
            ..Settings::default()
        };
        let result = direct.solve(&problem, &settings, &mut center);
        assert_eq!(result.status, Status::Optimal);
        assert!(
            result
                .x
                .as_chunks::<2>()
                .0
                .iter()
                .all(|pair| (pair[0] - 0.25).abs() < 1e-8 && (pair[1] - 0.75).abs() < 1e-8)
        );
        assert!(result.y.iter().all(|v| (v + 3.5).abs() < 1e-8));
    }

    #[test]
    fn slow_consensus_switches_to_newton_within_the_original_budget() {
        // Fix x[0] = 1 and propagate it through a chain of equalities.
        // The unique point has objective n/2. Cached ADMM steps alone
        // transmit the boundary condition slowly along the chain.
        let n = 256;
        let entries = (0..n)
            .map(|j| (j, j, 1.))
            .chain((1..n).map(|j| (j, j - 1, -1.)));

        let mut rhs = vec![0.; n];
        rhs[0] = 1.;
        let problem = Problem::minimize(
            vec![0.; n],
            Csr::from_triplets(n, n, entries).unwrap(),
            Bounds::equal_to(rhs).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(n, n, (0..n).map(|i| (i, i, 1.))).unwrap())
        .unwrap();
        let mut direct = Direct::new(&problem).unwrap();
        direct.enable_interior(&problem);

        let mut settings = Settings {
            tolerance: 1e-6,
            iteration_limit: 64,
            ..Settings::default()
        };

        let mut center = crate::pdlp::Point::zero(&problem);
        let short = direct.solve(&problem, &settings, &mut center);
        assert_eq!(short.status, Status::IterationLimit);
        assert_eq!(short.iterations, 64);

        let mut direct = Direct::new(&problem).unwrap();
        direct.enable_interior(&problem);
        settings.iteration_limit = 128;
        let mut center = crate::pdlp::Point::zero(&problem);
        let solved = direct.solve(&problem, &settings, &mut center);
        assert_eq!(solved.status, Status::Optimal, "{solved:?}");
        assert!(
            (65..128).contains(&solved.iterations),
            "{}",
            solved.iterations
        );
        assert!((solved.objective - n as f64 / 2.).abs() < 1e-5);
    }

    #[test]
    fn condensed_bounds_satisfy_full_system_after_penalty_updates() {
        let p = Problem::minimize(
            vec![1., -2.],
            Csr::from_triplets(1, 2, [(0, 0, 2.), (0, 1, -3.)]).unwrap(),
            Bounds::equal_to(vec![1.]).unwrap(),
            Bounds::new(vec![0., -1.], vec![3., -1.]).unwrap(),
        )
        .unwrap()
        .with_quadratic(
            Csr::from_triplets(2, 2, [(0, 0, 8.), (1, 1, 2.), (0, 1, 1.), (1, 0, 1.)]).unwrap(),
        )
        .unwrap();
        let mut direct = Direct::new(&p).unwrap();
        let scales = [direct.var_scale[0], direct.var_scale[1]];
        direct.objective = vec![scales[0], -2. * scales[1]];

        for factor in [1., 32., 0.001, 31.25] {
            if factor != 1. {
                direct.rescale(factor).unwrap();
            }
            direct.x.copy_from_slice(&[-0.5, 0.75]);

            let mut rhs = [0.; 3];

            for (i, split) in direct.split.iter_mut().enumerate() {
                split.z = [1., 2., -1.][i];
                split.lambda = [0.125, -0.75, 0.25][i];
                rhs[i] = split.z - split.lambda / split.penalty;
            }

            direct.step();
            let x = [direct.rhs[0], direct.rhs[1]];
            let a = [
                2. * scales[0] * direct.split[0].scale,
                -3. * scales[1] * direct.split[0].scale,
            ];

            let y = direct.rhs[2];
            let row = a[0] * x[0] + a[1] * x[1] - y / direct.split[0].penalty;
            assert!((row - rhs[0]).abs() < 1e-10);

            for j in 0..2 {
                let bound = &direct.split[j + 1];
                let d = scales[j] * bound.scale;
                let dual = bound.penalty * (d * x[j] - rhs[j + 1]);
                let qx = [8., 2.][j] * scales[j].powi(2) * x[j] + scales[0] * scales[1] * x[1 - j];
                let lhs = qx + PRIMAL_REGULARIZATION * x[j] + a[j] * y + d * dual;
                let expected = PRIMAL_REGULARIZATION * [-0.5, 0.75][j] - direct.objective[j];
                assert!((lhs - expected).abs() < 1e-9);
            }
        }
    }

    #[test]
    fn dense_newton_blocks_solve_the_original_equations() {
        // Uneven panels exercise the tails of dense updates inside sparse LDLᵀ.
        for n in [31, 32, 33, 257] {
            let mut entries = Vec::new();

            for i in 0..n {
                let scale = 2_f64.powi((i % 17) as i32 - 8);
                entries.push(Triplet::new(i, i, scale));
                entries.push(Triplet::new(n + i, n + i, -scale.recip()));

                for j in 0..n {
                    let value = ((i * 37 + j * 17 + i * j) % 101) as f64 - 50.5;
                    entries.push(Triplet::new(i, n + j, value / 128.));
                }
            }

            let mut factor = Factorization::factor(2 * n, &entries).unwrap();
            let rhs: Vec<_> = (0..2 * n).map(|i| 1. + (i % 13) as f64).collect();
            let mut x = rhs.clone();
            factor.solve_in_place(&mut x);

            let mut residual = rhs.clone();
            let mut scale = rhs;

            for Triplet { row, col, val } in entries {
                residual[row] -= val * x[col];
                scale[row] += (val * x[col]).abs();

                if row != col {
                    residual[col] -= val * x[row];
                    scale[col] += (val * x[row]).abs();
                }
            }

            for (r, s) in residual.iter().zip(scale) {
                assert!(r.abs() / s < 1e-11, "n={n}, residual={r}, scale={s}");
            }
        }
    }

    #[test]
    fn a_bound_update_reuses_the_factor_and_reports_maximization_duals() {
        let mut problem = Problem::maximize(
            vec![4.0],
            Csr::from_triplets(1, 1, [(0, 0, 1.0)]).unwrap(),
            Bounds::at_most(vec![1.0]).unwrap(),
            Bounds::free(1),
        )
        .unwrap()
        .with_quadratic(Csr::from_triplets(1, 1, [(0, 0, -2.0)]).unwrap())
        .unwrap();
        let mut direct = Direct::new(&problem).unwrap();
        let settings = Settings {
            tolerance: 1e-8,
            iteration_limit: 10_000,
            ..Settings::default()
        };

        let mut center = crate::pdlp::Point::zero(&problem);
        let first = direct.solve(&problem, &settings, &mut center);
        assert_eq!(first.status, Status::Optimal, "{first:?}");
        assert!((first.x[0] - 1.0).abs() < 1e-7);
        assert!((first.y[0] - 2.0).abs() < 1e-7);
        assert!((first.objective - 3.0).abs() < 1e-7);

        center.x = first.x;
        center.y = vec![-first.y[0]];
        let same = direct.solve(&problem, &settings, &mut center);
        assert_eq!(same.status, Status::Optimal);
        assert_eq!(same.iterations, 0);

        problem
            .set_row_bounds(Bounds::at_most(vec![1.5]).unwrap())
            .unwrap();
        let second = direct.solve(&problem, &settings, &mut center);
        assert_eq!(second.status, Status::Optimal, "{second:?}");
        assert!((second.x[0] - 1.5).abs() < 1e-7);
        assert!((second.y[0] - 1.0).abs() < 1e-7);
        assert!((second.objective - 3.75).abs() < 1e-7);

        problem.set_objective(vec![2.0]).unwrap();
        problem
            .set_var_bounds(Bounds::at_least(vec![1.2]).unwrap())
            .unwrap();
        center.x = second.x;
        center.y = vec![-second.y[0]];
        let third = direct.solve(&problem, &settings, &mut center);
        assert_eq!(third.status, Status::Optimal, "{third:?}");
        assert!((third.x[0] - 1.2).abs() < 1e-7);
        assert!(third.y[0].abs() < 1e-7);
        assert!((third.objective - 0.96).abs() < 1e-7);
    }
}
